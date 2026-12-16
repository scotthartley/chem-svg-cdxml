"""Per-species layout edits (references/schema/species.md): `flip_about` mirrors one side of an
acyclic bond, `wedge_on` picks the bond that carries a stereocenter's wedge or hash. Both act on
the RDKit mol before to_molecule (chem.prepare / from_smiles / from_molfile)."""

import copy
import itertools
import math
from pathlib import Path

import pytest
import yaml
from lxml import etree
from rdkit import Chem
from rdkit.Chem import rdDepictor

from chem_svg_cdxml import chem, colors, formula
from chem_svg_cdxml.figure import build_figure, spec_cdxml
from chem_svg_cdxml.geometry import point_in_polygon, reflect
from chem_svg_cdxml.spec import Spec, formula_mols
from chem_svg_cdxml.species import molecules, scheme_molecules

BIARYL = "c1ccccc1[c:1]1[cH:2]c[c:4]([CH2:5][CH3:6])cc1"
ALANINE = "[CH3:1][C@@:2]([H:9])([NH2:3])[C:4](=O)[OH:5]"
PENICILLIN = "CC1(C)S[C@H:2]([C@H:3](N2C(=O)c3ccccc3C2=O)C(=O)OC(C)(C)C)[NH:4][C@H:5]1C(=O)O"


def _spec(species: dict, **extra) -> Spec:
    return Spec.model_validate({"species": species, **extra})


def _one(species: dict, base: Path = Path(".")) -> chem.Molecule:
    m, = molecules(_spec({"x": species}), base)
    return m


def _by_map(m: chem.Molecule) -> dict[int, chem.Atom]:
    return {a.map: a for a in m.atoms if a.map}


def _drawn_smiles(mol: Chem.Mol, m: chem.Molecule) -> str:
    """The stereo the drawing shows: `mol` (same atom order as m) with m's coordinates and wedges,
    its chiral tags rebuilt from them (as chem._wedge_kind judges)."""
    w = Chem.RWMol(mol)
    for b in w.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
        b.ClearProp("_MolFileBondStereo")
    conf = Chem.Conformer(w.GetNumAtoms())
    for a in m.atoms:
        conf.SetAtomPosition(a.idx, (a.x, -a.y, 0.0))
    w.RemoveAllConformers()
    w.AddConformer(conf)
    for b in m.bonds:
        if not b.stereo:
            continue
        rb = w.GetBondBetweenAtoms(b.a, b.b)
        if rb.GetBeginAtomIdx() != b.a:
            bt = rb.GetBondType()
            w.RemoveBond(b.a, b.b)
            w.AddBond(b.a, b.b, bt)
            rb = w.GetBondBetweenAtoms(b.a, b.b)
        rb.SetBondDir({"wedge": Chem.BondDir.BEGINWEDGE, "hash": Chem.BondDir.BEGINDASH}[b.stereo])
    t = w.GetMol()
    t.UpdatePropertyCache(strict=False)
    for a in t.GetAtoms():
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignChiralTypesFromBondDirs(t)
    Chem.AssignStereochemistry(t, cleanIt=True, force=True)
    return Chem.MolToSmiles(t)


def _want(mol: Chem.Mol) -> str:
    ref = Chem.Mol(mol)
    Chem.AssignStereochemistry(ref, cleanIt=True, force=True)
    return Chem.MolToSmiles(ref)


# --------------------------------------------------------------------------- flip_about


def test_flip_mirrors_the_smaller_side():
    m0, m1 = _one({"smiles": BIARYL}), _one({"smiles": BIARYL, "flip_about": ["4-5"]})
    by0, by1 = _by_map(m0), _by_map(m1)
    a, b = by0[4].p, by0[5].p
    moved = {by0[5].idx, by0[6].idx}  # the ethyl (2 atoms) moves, not the biaryl (12)
    for p, q in zip(m0.atoms, m1.atoms):
        want = reflect(p.p, a, b) if p.idx in moved else p.p
        assert q.p == pytest.approx(want, abs=1e-6)
    assert by1[6].p != pytest.approx(by0[6].p, abs=0.5)  # the CH3 did move
    for b0, b1 in zip(m0.bonds, m1.bonds):
        assert math.dist(m1.atoms[b1.a].p, m1.atoms[b1.b].p) == \
            pytest.approx(math.dist(m0.atoms[b0.a].p, m0.atoms[b0.b].p), abs=1e-6)


def test_flip_moves_a_ring():
    """The pyrazine case: the moved side may hold a ring."""
    s = "CCCC[CH2:1][CH2:2][CH2:3][c:4]1[cH:5]n[cH:6][cH:7]n1"  # chain 7 atoms, ring 6
    m0, m1 = _one({"smiles": s}), _one({"smiles": s, "flip_about": ["3-4"]})
    by0, by1 = _by_map(m0), _by_map(m1)
    a, b = by0[3].p, by0[4].p
    for k in (5, 6, 7):
        assert by1[k].p == pytest.approx(reflect(by0[k].p, a, b), abs=1e-6)
    for k in (1, 2, 3, 4):
        assert by1[k].p == pytest.approx(by0[k].p, abs=1e-6)


def test_two_flips_apply_in_order():
    s = "[CH3:1][CH2:2][CH2:3][CH2:4][CH2:5][CH2:6][CH2:7][CH3:8]"
    m0 = _one({"smiles": s, "orientation": {"rotate": 0}})
    m2 = _one({"smiles": s, "orientation": {"rotate": 0}, "flip_about": ["2-3", "6-7"]})
    by0, by2 = _by_map(m0), _by_map(m2)
    assert by2[1].p == pytest.approx(reflect(by0[1].p, by0[2].p, by0[3].p), abs=1e-6)
    assert by2[8].p == pytest.approx(reflect(by0[8].p, by0[6].p, by0[7].p), abs=1e-6)
    for k in range(2, 8):
        assert by2[k].p == pytest.approx(by0[k].p, abs=1e-6)


@pytest.mark.parametrize("key, msg", [("1-2", "flip_about 1-2: a ring bond"),
                                      ("4-99", "no atom has map number 99"),
                                      ("2-4", "atoms 2 and 4 are not bonded"),
                                      ("4_5", "must look like '1-2'")])
def test_flip_refused(key, msg):
    with pytest.raises(ValueError, match=msg):
        _one({"smiles": BIARYL, "flip_about": [key]})


@pytest.mark.parametrize("extra", [{"lewis": True}, {"chair": True}])
def test_flip_clashes(extra):
    with pytest.raises(ValueError, match="flip_about can't be combined with"):
        _spec({"x": {"smiles": "C1CCCCC1", "flip_about": ["1-2"], **extra}})


def test_flip_keeps_stereo():
    s = "c1ccccc1[CH2:1][C@@H:2]([NH2:3])[C:4](=O)[OH:5]"
    for flip in ("1-2", "2-3", "2-4"):
        m = _one({"smiles": s, "flip_about": [flip]})
        assert any(b.stereo for b in m.bonds)
        mol = chem.parse_smiles(s)
        assert _drawn_smiles(mol, m) == _want(mol), flip


def test_flip_keeps_a_molfiles_stereo(tmp_path):
    """Stored molfile wedges on the moved side become chiral tags first (chem._wedges_to_tags)."""
    src = Chem.MolFromSmiles("c1ccccc1[CH2:1][C@@H:2]([NH2:3])[C:4](=O)[OH:5]")
    rdDepictor.Compute2DCoords(src)
    Chem.WedgeMolBonds(src, src.GetConformer())
    (tmp_path / "x.mol").write_text(Chem.MolToMolBlock(src))
    mol = chem.parse_molfile((tmp_path / "x.mol").read_text())
    assert any(b.HasProp("_MolFileBondStereo") for b in mol.GetBonds())
    for flip in ("1-2", "2-4"):
        m = _one({"molfile": "x.mol", "flip_about": [flip]}, tmp_path)
        assert _drawn_smiles(mol, m) == _want(mol), flip


def test_flip_carries_into_an_aligned_product():
    a_smi = "[CH3:10][CH2:11][CH2:12][CH2:1][CH2:2][CH2:3][c:4]1[cH:5]n[cH:6][cH:7]n1"
    spec = _spec({"a": {"smiles": a_smi, "flip_about": ["3-4"]},
                  "b": {"smiles": "[CH3:10][CH2:11][CH2:12][CH:1]([OH:8])[CH2:2][CH2:3][c:4]1[cH:5]n[cH:6][cH:7]n1"}},
                 steps=[{"from": "a", "to": "b"}])
    plain = _spec({"a": {"smiles": a_smi}})
    mols = scheme_molecules(spec, Path("."))
    p0, = molecules(plain, Path("."))
    a, b = _by_map(mols["a"]), _by_map(mols["b"])
    assert a[5].p != pytest.approx(_by_map(p0)[5].p, abs=0.5)  # the reactant's ring was flipped
    for k in range(2, 8):
        assert b[k].p == pytest.approx(a[k].p, abs=1e-3), k


# --------------------------------------------------------------------------- wedge_on


def _marks_at(m: chem.Molecule, c: int) -> list[chem.Bond]:
    return [b for b in m.bonds if b.stereo and b.a == _by_map(m)[c].idx]


@pytest.mark.parametrize("n", [1, 3, 4, 9])
def test_wedge_on_a_neighbor(n):
    m = _one({"smiles": ALANINE, "wedge_on": [f"2-{n}"]})
    by = _by_map(m)
    marks = [b for b in m.bonds if b.stereo]
    assert len(marks) == 1
    assert (marks[0].a, marks[0].b) == (by[2].idx, by[n].idx)
    mol = chem.parse_smiles(ALANINE)
    assert _drawn_smiles(mol, m) == _want(mol)


def test_wedge_on_moves_the_penicillin_wedge_off_the_ring():
    """inbox 2026-12-01: ring C2's mark sat on the ring C2-NH bond."""
    plain = _one({"smiles": PENICILLIN})
    by = _by_map(plain)
    assert [(b.a, b.b) for b in _marks_at(plain, 2)] == [(by[2].idx, by[4].idx)]  # the issue as reported
    m = _one({"smiles": PENICILLIN, "wedge_on": ["2-3"]})
    by = _by_map(m)
    assert [(b.a, b.b) for b in _marks_at(m, 2)] == [(by[2].idx, by[3].idx)]
    assert len(_marks_at(m, 3)) == 1 and len(_marks_at(m, 5)) == 1  # the other centers keep theirs
    mol = chem.parse_smiles(PENICILLIN)
    assert _drawn_smiles(mol, m) == _want(mol)


def test_wedge_on_a_molfile_keeps_its_stereo(tmp_path):
    src = Chem.MolFromSmiles(ALANINE)
    rdDepictor.Compute2DCoords(src)
    Chem.WedgeMolBonds(src, src.GetConformer())
    (tmp_path / "x.mol").write_text(Chem.MolToMolBlock(src))
    mol = chem.parse_molfile((tmp_path / "x.mol").read_text())
    for n in (1, 3, 4):
        m = _one({"molfile": "x.mol", "wedge_on": [f"2-{n}"]}, tmp_path)
        assert [b.b for b in m.bonds if b.stereo] == [_by_map(m)[n].idx]
        assert _drawn_smiles(mol, m) == _want(mol)


@pytest.mark.parametrize("species, msg", [
    ({"smiles": ALANINE, "wedge_on": ["4-5"]}, "wedge_on 4-5: atom 4 is not a stereocenter"),
    ({"smiles": ALANINE, "wedge_on": ["2-5"]}, "wedge_on 2-5: atoms 2 and 5 are not bonded"),
    ({"smiles": ALANINE, "wedge_on": ["2-7"]}, "no atom has map number 7"),
    ({"smiles": "[CH3:1][C@H:2]1CC[C@@H:3]([OH:4])CC1", "chair": True, "wedge_on": ["2-1"]},
     "atom 2 is in the chair ring"),
])
def test_wedge_on_refused(species, msg):
    with pytest.raises(ValueError, match=msg):
        _one(species)


def test_wedge_on_lewis_refused():
    with pytest.raises(ValueError, match="wedge_on can't be combined with lewis"):
        _spec({"x": {"smiles": "[CH4:1]", "lewis": True, "wedge_on": ["1-2"]}})


def test_wedge_on_a_bond_with_another_centers_mark():
    mol = chem.parse_smiles("[CH3:1][C@@H:2]([F:5])[C@@H:3]([Cl:4])[Br:6]")
    rdDepictor.Compute2DCoords(mol)
    b23 = mol.GetBondBetweenAtoms(1, 3).GetIdx()
    marks = {b23: ("wedge", 1)}  # center 2's mark on 2-3
    with pytest.raises(ValueError, match="carries stereocenter 2's mark"):
        chem._wedge_on(mol, marks, [(3, 2)])


def test_wedge_on_the_bonds_that_already_carry_the_marks():
    """inbox 2026-12-04: when both named bonds carry their centers' default marks, neither center
    lost its mark before the other was judged (it was reported as 'not a stereocenter')."""
    mol = chem.parse_smiles("[CH3:1][C@@H:2]([F:5])[C@@H:3]([Cl:4])[Br:6]")
    rdDepictor.Compute2DCoords(mol)
    for b in mol.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
    b25, b34 = (mol.GetBondBetweenAtoms(i, j).GetIdx() for i, j in ((1, 2), (3, 4)))
    # the one pair of marks on 2-5 and 3-4 that draws the SMILES's stereo, each center judged with the other's
    marks, = [m for k2, k3 in itertools.product(("wedge", "hash"), repeat=2)
              for m in [{b25: (k2, 1), b34: (k3, 3)}]
              if chem._wedge_kind(mol, {b34: m[b34]}, 1, 2) == k2 and chem._wedge_kind(mol, {b25: m[b25]}, 3, 4) == k3]
    assert chem._wedge_on(mol, marks, [(2, 5), (3, 4)]) == marks


def test_wedge_on_penicillin_amine_with_its_ester_abbreviated():
    """inbox 2026-12-04 (sheehan_penicillin_v): with CO2t-Bu abbreviated, RDKit's marks sit on 2-4 and 3-5."""
    smi = "CC1(C)S[C@H:2]([C@H:3]([NH2:1])[C:5](=O)OC(C)(C)C)[NH:4][C@H]1C(=O)O"
    m = _one({"smiles": smi, "abbreviate": ["CO2t-Bu"], "wedge_on": ["2-4", "3-5"]})
    by = _by_map(m)
    assert [(b.a, b.b) for b in _marks_at(m, 2)] == [(by[2].idx, by[4].idx)]
    assert [(b.a, b.b) for b in _marks_at(m, 3)] == [(by[3].idx, by[5].idx)]


# --------------------------------------------------------------------------- show_h

# inbox 2026-12-03: two ring stereocenters, one with an odd number of ring-closure digits after it
# (where a hand edit [C@@H:2]1 -> [C@@:2]1([H]) inverts the center)
RING = "CO[C@H:1]1[C@@H:2](O)CC[C@@H:3]2CCCC[C@H:4]12"


def _h_marks(m: chem.Molecule) -> dict[int, str]:
    """center map -> kind, for marks drawn on a bond from a mapped center to an H atom."""
    by_idx = {a.idx: a for a in m.atoms}
    return {by_idx[b.a].map: b.stereo for b in m.bonds
            if b.stereo and by_idx[b.b].element == "H" and by_idx[b.a].map}


@pytest.mark.parametrize("ids", [[1, 2], [3], [1, 2, 3]])
def test_show_h_draws_the_h_with_the_mark(ids):
    m = _one({"smiles": RING, "show_h": ids})
    assert sum(a.element == "H" for a in m.atoms) == len(ids)
    assert set(_h_marks(m)) == set(ids)
    mol = chem.show_hs(chem.parse_smiles(RING), ids)
    assert _drawn_smiles(mol, m) == _want(mol)
    plain = chem.parse_smiles(RING)
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == Chem.MolToSmiles(plain)  # the same stereo as written


def test_show_h_in_a_scheme_and_its_formula():
    spec = _spec({"a": {"smiles": RING, "show_h": [1, 2]}, "b": {"smiles": RING, "show_h": [1, 2]}},
                 steps=[{"from": "a", "to": "b"}])
    ms = scheme_molecules(spec, Path("."))
    for m in ms.values():
        assert set(_h_marks(m)) == {1, 2}
    mol, = formula_mols(spec.species["a"], Path("."))  # the shown H's count once
    assert formula.hill(*formula.count(mol)[:2]) == "C11H20O2"


ENONE = "CO[C@H]1[C@@H](C[C@@H:20]2C=CC(=O)C[C@@H:15]2[C@@H]1C(=O)OC)OC(C)=O"


def test_show_h_on_a_pinned_ring_fusion_points_out():
    # inbox 2026-12-04: aligned to a quinone Diels-Alder adduct, the fusion atoms are pinned and
    # CoordGen put their new H's inside the rings, crowding the C=C; they go to the open gap
    spec = _spec({"ref": {"smiles": "O=C1C=C[C@@H:20]2CC=CC[C@@H:15]2C1=O"},
                  "enone": {"smiles": ENONE, "show_h": [15, 20]}}, steps=[{"from": "ref", "to": "enone"}])
    m = scheme_molecules(spec, Path("."))["enone"]
    by_idx = {a.idx: a for a in m.atoms}
    hs = [a for a in m.atoms if a.element == "H"]
    assert len(hs) == 2
    for h in hs:
        (c, _), = m.neighbors(h.idx)
        for ring in m.rings:
            if c in ring:
                assert not point_in_polygon(h.p, [by_idx[i].p for i in ring])
    assert set(_h_marks(m)) == {15, 20}
    mol = chem.show_hs(chem.parse_smiles(ENONE), [15, 20])
    assert _drawn_smiles(mol, m) == _want(mol)  # the stereo as written


def test_show_h_on_a_non_stereo_atom():
    m = _one({"smiles": "CC[CH:1]=O", "show_h": [1]})
    assert [a.element for a in m.atoms].count("H") == 1
    assert not any(b.stereo for b in m.bonds)


@pytest.mark.parametrize("species, msg", [
    ({"smiles": RING, "show_h": [99]}, "show_h: no atom with id 99"),
    ({"smiles": "CC(=O)[OH:1]", "show_h": ["2"]}, r"show_h: atom 2 \(C\) has no implicit H"),
])
def test_show_h_refused(species, msg):
    with pytest.raises(ValueError, match=msg):
        _one(species)


def test_show_h_lewis_refused():
    with pytest.raises(ValueError, match="show_h can't be combined with lewis"):
        _spec({"x": {"smiles": "[CH4:1]", "lewis": True, "show_h": [1]}})


def test_show_h_molfile_refused():
    # Chem.AddHs would put the H at the origin, and the molfile's own wedges stay where they are
    with pytest.raises(ValueError, match=r"show_h can't be combined with molfile \(draw the H atom in the molfile"):
        _spec({"x": {"molfile": "x.mol", "show_h": [1]}})


def _figure_h_marks(tmp_path: Path, data: dict) -> dict[str, dict[int, str]]:
    """species -> {center map: mark on its shown H}, from the built figure."""
    p = tmp_path / "f.yaml"
    p.write_text(yaml.safe_dump({"preset": "acs1996", **data}))
    return {n: _h_marks(pl.mol) for n, pl in build_figure(p).species.items()}


PROLINE = "OC(=O)[C@@H:1]1CCCN1"


def test_show_h_in_resonance(tmp_path):
    # the sigma complex's sp3 C with its H shown in each contributor (the H isn't mapped: alignment by maps)
    sig = "[CH:1]1([N+:8](=[O:9])[O-:10])"
    species = {"a": f"{sig}[CH:2]=[CH:3][CH:4]=[CH:5][CH+:6]1", "b": f"{sig}[CH:2]=[CH:3][CH+:4][CH:5]=[CH:6]1",
               "c": f"{sig}[CH+:2][CH:3]=[CH:4][CH:5]=[CH:6]1"}
    p = tmp_path / "r.yaml"
    p.write_text(yaml.safe_dump({"preset": "acs1996", "species": {
        n: {"smiles": s, "abbreviate": ["NO2"], "show_h": [1]} for n, s in species.items()},
        "steps": [{"resonance": list(species)}]}))
    f = build_figure(p)
    for pl in f.species.values():
        assert [a.element for a in pl.mol.atoms].count("H") == 1


def test_show_h_in_a_cycle(tmp_path):
    marks = _figure_h_marks(tmp_path, {
        "species": {"proline": {"smiles": PROLINE, "show_h": [1]},
                    "iminium": {"smiles": "OC(=O)[C@@H:1]1CCC[N+]1=C1CCCCC1", "show_h": [1]}},
        "cycle": {"steps": [{"from": "proline", "to": "iminium", "in": "cyclohexanone", "out": "H2O"},
                            {"from": "iminium", "to": "proline", "in": "H2O"}]}})
    assert all(set(m) == {1} for m in marks.values())


def test_show_h_in_a_mechanism_inverts():
    f = build_figure(Path(__file__).resolve().parents[1] / "examples/m3/m3_sn2_inversion_x1.0.yaml")
    sub, prod = f.species["bromobutane"].mol, f.species["butanol"].mol
    assert _h_marks(sub) == {2: "wedge"} and _h_marks(prod) == {2: "hash"}  # the same frame (aligned), inverted


def test_highlight_colours_the_shown_h(tmp_path):
    p = tmp_path / "h.yaml"
    p.write_text(yaml.safe_dump({"preset": "acs1996", "species": {
        "x": {"smiles": "CC[C@@H:1](O)C", "show_h": [1], "highlight": {"atoms": [1]}},
        "y": {"smiles": "CC[C@@H:1](O)[CH3:2]", "show_h": [1, 2], "highlight": {"atoms": [2]}}}}))
    f = build_figure(p)
    hs = {n: [a.color for a in pl.mol.atoms if a.element == "H"] for n, pl in f.species.items()}
    verm = colors.PALETTE["vermillion"]
    assert hs["x"] == [verm]
    assert (hs["y"].count(verm), hs["y"].count(None)) == (3, 1)  # the methyl's three H's; not the center's



def test_highlighted_metal_leaves_its_hydride_black(tmp_path):
    """r4 heck_cycle (user, 2026-12-04): an explicit H on a d-block metal is a hydride ligand, not the
    metal's own H; a highlighted Pd stays the only coloured atom. On carbon the H still takes the colour."""
    p = tmp_path / "h.yaml"
    p.write_text(yaml.safe_dump({"preset": "acs1996", "species": {
        "pdh": {"smiles": "I[Pd@SP2:1]([H])(<-P(C)(C)C)<-P(C)(C)C", "highlight": {"atoms": [1]}},
        "ch": {"smiles": "C[CH:2]([H])O", "highlight": {"atoms": [2]}}}}))
    f = build_figure(p)
    verm = colors.PALETTE["vermillion"]
    pd_atoms = f.species["pdh"].mol.atoms
    assert [a.color for a in pd_atoms if a.element == "H"] == [None]
    assert [a.color for a in pd_atoms if a.element == "Pd"] == [verm]
    ch = [a.color for a in f.species["ch"].mol.atoms if a.element == "H"]
    assert ch and set(ch) == {verm}  # a written [H] draws all the carbon's H's, each coloured


PHENOXIDE_SN2 = {"preset": "acs1996", "species": {
    "phenoxide": {"smiles": "[O-:1]c1ccccc1"},
    "metf": {"smiles": "[CH3:2][O:3]S(=O)(=O)C(F)(F)F", "abbreviate": ["OTf"], "show_carbons": "terminal"},
    "anisole": {"smiles": "[O:1]([CH3:2])c1ccccc1", "show_carbons": "terminal"},
    "triflate": {"smiles": "[O-:3]S(=O)(=O)C(F)(F)F", "abbreviate": ["OTf"]}},
    "steps": [{"from": ["phenoxide", "metf"], "to": ["anisole", "triflate"],
               "arrows": [{"from": "lp(1)", "to": "between(1,2)"}, {"from": "bond(2-3)", "to": "atom(3)"}]}]}


def _o_side(tmp_path, data) -> float:
    p = tmp_path / "s.yaml"
    p.write_text(yaml.safe_dump(data))
    m = build_figure(p).species["phenoxide"].mol
    xs = [a.x for a in m.atoms]
    o, = [a for a in m.atoms if a.map == 1]
    return o.x - (min(xs) + max(xs)) / 2


def test_a_reactant_turns_its_arrow_atom_toward_its_partner(tmp_path):
    """r4 metf_sn2 (user, 2026-12-04): phenoxide's O- faced away from MeOTf and the arrow arched over
    the ring. Without `orientation` it is mirrored to face its partner (on its right); an explicit
    `orientation` keeps the layout as written."""
    assert _o_side(tmp_path, PHENOXIDE_SN2) > 0
    pinned = copy.deepcopy(PHENOXIDE_SN2)
    pinned["species"]["phenoxide"]["orientation"] = {"flip_h": False}
    assert _o_side(tmp_path, pinned) < 0


def _marked_neighbour(smiles: str) -> str:
    m = _one({"smiles": smiles})
    b, = [b for b in m.bonds if b.stereo]
    return "".join(sorted(m.atoms[i].element for i in (b.a, b.b)))  # the center is C: "CO", "CN", "CC"


def test_a_centers_mark_goes_on_its_bond_to_a_heteroatom():
    """r4 inversion (user, 2026-12-04): (R)-1-phenylethanol had its wedge on C-CH3 while its mesylate
    and azide had theirs on the bond to O / N. ChemDraw's m1_set alanine hashes C-NH2 too."""
    assert _marked_neighbour("C[C@@H](O)c1ccccc1") == "CO"
    assert _marked_neighbour("C[C@@H](N)C(=O)O") == "CN"


def test_a_new_end_group_takes_the_leaving_groups_place(tmp_path):
    """r4 no_reaction (user, 2026-12-04): CH3CH2Br -> CH3CH2N3 shares two atoms, too few to align, and
    the azide was drawn with N3 on the far side. One swapped terminal atom now aligns: N3 where Br was."""
    p = tmp_path / "s.yaml"
    p.write_text(yaml.safe_dump({"preset": "acs1996", "species": {
        "etbr": {"smiles": "CCBr"}, "etn3": {"smiles": "CCN=[N+]=[N-]", "abbreviate": ["N3"]}},
        "steps": [{"from": "etbr", "to": "etn3"}]}))
    f = build_figure(p)

    def end_side(name, el):
        m = f.species[name].mol
        xs = [a.x for a in m.atoms]
        end, = [a for a in m.atoms if a.abbrev == "N3" or a.element == el]
        return end.x < (min(xs) + max(xs)) / 2
    assert end_side("etbr", "Br") == end_side("etn3", "N3")


PROCAINE_N = "Nc1ccc(cc1)C(=O)OCC[N:1](CC)CC"


def _procaine(tmp_path, text):
    p = tmp_path / "s.yaml"
    p.write_text(yaml.safe_dump({"preset": "acs1996", "species": {
        "procaine": {"smiles": PROCAINE_N, "salt": {"atom": 1, "text": text}}}}))
    return build_figure(p).species["procaine"]


def test_a_hydrohalide_on_an_n_without_a_free_end_is_drawn_as_its_ion_pair(tmp_path):
    """r4 retro_salt (user, 2026-12-04: the protonated N with the chloride floating near it): procaine's
    chain N has bonds on both sides, so its HCl is drawn as N+ with an explicit N–H bond into its open gap
    (below) and a free Cl−. An NH label with three bonds can't be stored: ChemDraw re-lays it (phase 8)."""
    pl = _procaine(tmp_path, "HCl")
    n, = [a for a in pl.mol.atoms if a.map == 1]
    assert (n.charge, n.num_h) == (1, 0) and pl.mol.salt is None
    (j, _), = [(j, b) for j, b in pl.mol.neighbors(n.idx) if pl.mol.atoms[j].element == "H"]
    h = pl.mol.atoms[j]
    assert h.y > n.y and abs(h.x - n.x) < 0.5  # below N (y down), in the gap between its three bonds
    cl, = [a for a in pl.mol.atoms if a.element == "Cl"]
    assert cl.charge == -1 and pl.mol.degree(cl.idx) == 0
    assert ((cl.x - n.x) ** 2 + (cl.y - n.y) ** 2) ** 0.5 <= 2.01 * 14.4  # near its N (at most 2 bond lengths)


def test_another_salt_on_an_atom_without_a_free_end_sits_beside_the_structure_on_its_side(tmp_path):
    """A salt that is not a hydrohalide (no single ion to draw) goes beside the structure on the N's side,
    on its baseline (place_salt)."""
    pl = _procaine(tmp_path, "H2SO4")
    n, = [a for a in pl.mol.atoms if a.map == 1]
    assert pl.mol.salt == "H2SO4" and pl.mol.atoms[pl.mol.salt_at] is n and n.charge == 0
    xs = [a.x for a in pl.mol.atoms]
    assert n.x < (min(xs) + max(xs)) / 2  # the N is on the left: the salt is too

# --------------------------------------------------------------------------- CDXML


def test_wedge_on_in_cdxml(tmp_path):
    spec = tmp_path / "w.yaml"
    spec.write_text(f'species:\n  ala: {{smiles: "{ALANINE}", wedge_on: ["2-3"]}}\n')
    m = _one({"smiles": ALANINE, "wedge_on": ["2-3"]})
    kind, = [b.stereo for b in m.bonds if b.stereo]
    root = etree.fromstring(spec_cdxml(spec, warn=lambda s: None).encode())
    nodes = {n.get("id"): n for n in root.iter("n")}
    shown = [b for b in root.iter("b") if b.get("Display")]
    assert len(shown) == 1
    b, = shown
    assert b.get("Display") == {"wedge": "WedgeBegin", "hash": "WedgedHashBegin"}[kind]
    assert nodes[b.get("B")].get("Element") is None  # the narrow end is the carbon (C has no Element)
    assert nodes[b.get("E")].get("Element") == "7"


# --------------------------------------------------------------------------- in each context (feature matrix)

_EDITS = {
    "mechanism": {
        "species": {"hydroxide": {"smiles": "[H][O-:1]"},
                    "bromobutane": {"smiles": "[CH3:5][CH2:4][C@@H:2]([CH3:6])[Br:3]", "wedge_on": ["2-6"], "flip_about": ["2-4"]},
                    "butanol": {"smiles": "[CH3:5][CH2:4][C@H:2]([CH3:6])[OH:1]", "wedge_on": ["2-6"]},
                    "bromide": {"smiles": "[Br-:3]"}},
        "steps": [{"from": ["hydroxide", "bromobutane"], "to": ["butanol", "bromide"], "arrows": [
            {"type": "two_electron", "from": "lp(1)", "to": "between(1,2)"},
            {"type": "two_electron", "from": "bond(2-3)", "to": "atom(3)"}]}]},
    "resonance": {
        "species": {"a": {"smiles": "[CH3:11][CH2:12][C@@H:13]([CH3:14])[C:1](=[O:2])[CH2-:3]",
                          "flip_about": ["12-13"], "wedge_on": ["13-14"]},
                    "b": {"smiles": "[CH3:11][CH2:12][C@@H:13]([CH3:14])[C:1]([O-:2])=[CH2:3]",
                          "flip_about": ["12-13"], "wedge_on": ["13-14"]}},
        "steps": [{"resonance": ["a", "b"]}]},
    "cycle": {
        "species": {"proline": {"smiles": "[OH:3][C:2](=O)[C@@H:1]1CCC[NH:4]1", "wedge_on": ["1-4"], "flip_about": ["1-2"]},
                    "iminium": {"smiles": "[OH:3][C:2](=O)[C@@H:1]1CCC[N+:4]1=C1CCCCC1", "wedge_on": ["1-4"]}},
        "cycle": {"steps": [{"from": "proline", "to": "iminium", "in": "cyclohexanone", "out": "H2O"},
                            {"from": "iminium", "to": "proline", "in": "H2O"}]}},
}


@pytest.mark.parametrize("context", list(_EDITS))
def test_wedge_on_and_flip_about_in_context(context, tmp_path):
    data = _EDITS[context]
    p = tmp_path / "e.yaml"
    p.write_text(yaml.safe_dump({"preset": "acs1996", **data}))
    f = build_figure(p)
    for name, sp in data["species"].items():
        if "wedge_on" not in sp:
            continue
        m = f.species[name].mol
        by_idx = {a.idx: a.map for a in m.atoms}
        marked = {frozenset((by_idx[b.a], by_idx[b.b])) for b in m.bonds if b.stereo}
        c, n = map(int, sp["wedge_on"][0].split("-"))
        assert marked == {frozenset((c, n))}, name


def test_an_ion_pairs_nh_is_stored_as_an_explicit_bond(tmp_path):
    """ChemDraw re-lays an NH label with three bonds beside N, through a bond, whatever is stored (phase 8
    re-save, 2026-12-04): the ion pair's N+ has no H in its label but a bond to an H node; the X− is its own node."""
    spec = tmp_path / "s.yaml"
    spec.write_text(yaml.safe_dump({"preset": "acs1996", "species": {
        "procaine": {"smiles": PROCAINE_N, "salt": {"atom": 1, "text": "HCl"}}}}))
    root = etree.fromstring(spec_cdxml(spec, warn=lambda s: None).encode())
    nh, = [n for n in root.iter("n") if n.get("Charge") == "1"]
    hs = {n.get("id") for n in root.iter("n") if n.get("Element") == "1"}
    cl, = [n for n in root.iter("n") if n.get("Element") == "17"]
    assert nh.get("NumHydrogens") == "0" and len(hs) == 1
    assert any({b.get("B"), b.get("E")} == {nh.get("id")} | hs for b in root.iter("b"))
    assert cl.get("Charge") == "-1"
