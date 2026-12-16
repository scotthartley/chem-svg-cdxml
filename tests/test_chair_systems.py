"""Fused and spiro chairs and the boat (chair.py, style-spec.md §14.3, F8).

The rules are checked on their own (exact template copies, fits, the boat's mirror) and against
chair_2_x1.0 where ChemDraw's drawing is a template (trans-decalin) or close to our rule
(hand-drawn cis-decalin and spiro cyclopentane). Axial / equatorial substituents on conformationally
locked trans-decalins are checked against an MMFF minimum, which does not depend on our face logic.
"""

import math
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chem_svg_cdxml import chair, chem
from chem_svg_cdxml.preset import load_preset

PRESET = load_preset("acs1996")
BL = PRESET.lengths.bond_length


def _opts(**kw) -> chem.LayoutOptions:
    """A chair's layout options (chem.prepare), its templates from PRESET."""
    return chem.LayoutOptions(preset=PRESET, chair=chem.ChairSpec(**kw))
REF = Path(__file__).resolve().parents[1] / "reference_renders" / "chemdraw" / "chair_2_x1.0.cdxml"

TRANS = "C1CC[C@H]2CCCC[C@@H]2C1"
CIS = "C1CC[C@H]2CCCC[C@H]2C1"
SPIRO5 = "C1CCC2(CC1)CCCC2"
SPIRO6 = "C1CCC2(CC1)CCCCC2"


def _prep(smi, **kw):
    p = chem.prepare(chem.parse_smiles(smi), "t", BL, opts=_opts(**kw))
    return p, p.molecule()


def _axial(smi, **kw):
    """Indices of the substituents drawn axial (vertical bonds off the ring)."""
    p, mol = _prep(smi, **kw)
    ring = set(p.geometric_stereo)
    return {a.idx for a in mol.atoms if a.idx not in ring
            for j, _ in mol.neighbors(a.idx) if j in ring and abs(mol.atoms[j].p[0] - a.p[0]) < 0.05}


def _bonds(mol):
    return [math.dist(mol.atoms[b.a].p, mol.atoms[b.b].p) for b in mol.bonds]


def test_trans_decalin_is_two_template_chairs():
    """Each ring repeats the template's vertex set up to a translation (y up or down: Molecule vs template)."""
    _, mol = _prep(TRANS)
    tpl = [tuple(v) for v in PRESET.chair.vertices]
    for ring in chair._rings_of(chem.parse_smiles(TRANS), 6):
        pts = [mol.atoms[i].p for i in ring]
        best = min(max(min(math.dist((q[0] - pts[0][0] + t0[0], sy * (q[1] - pts[0][1]) + t0[1]), t) for t in tpl)
                       for q in pts) for t0 in tpl for sy in (1, -1))
        assert best < 0.08  # the second ring is fitted to the shared bond: the template's bonds differ by 0.08 pt


def test_cis_decalin_second_ring_leaves_axial_and_equatorial():
    """Of the two bonds that leave the shared bond into the second ring, one is vertical (axial; within
    1°: the ring is fitted by least squares)."""
    p, mol = _prep(CIS)
    a, b = chair._rings_of(chem.parse_smiles(CIS), 6)
    shared = [i for i in a if i in b]
    vertical = {tuple(r): sum(1 for i in shared for j, _ in mol.neighbors(i) if j in other and j not in r
                       and abs(mol.atoms[j].x - mol.atoms[i].x) < BL * math.sin(math.radians(1)))
                for r, other in ((a, b), (b, a))}
    assert sorted(vertical.values()) == [0, 1]
    assert BL * 0.97 < min(_bonds(mol)) and max(_bonds(mol)) < BL * 1.02


def test_spiro_pentagon_has_equal_bonds_and_is_symmetric():
    s, ax_end, eq_end = (0.0, 0.0), (0.0, BL), (-BL * math.cos(math.radians(15)), -BL * math.sin(math.radians(15)))
    p, q = chair.spiro_pentagon(s, ax_end, eq_end)
    for u, v in ((ax_end, p), (p, q), (q, eq_end)):
        assert math.dist(u, v) == pytest.approx(BL, abs=1e-6)
    assert math.dist(s, p) == pytest.approx(math.dist(s, q), abs=1e-6)


def test_boat_bow_mirrors_the_stern_and_keeps_the_chair_end():
    f = chair.boat_frame(PRESET.chair)
    bow, fl, fr, stern, br, bl = f.pts
    cx = (fl[0] + fr[0] + br[0] + bl[0]) / 4
    assert bow == pytest.approx((2 * cx - stern[0], stern[1]))
    assert fl[1] == pytest.approx(fr[1]) and br[1] == pytest.approx(bl[1], abs=0.01)  # middle bonds horizontal
    # the stern's bonds are the chair's own (14.40 pt at the preset)
    assert math.dist(fr, stern) == pytest.approx(14.40, abs=0.02)
    assert math.dist(br, stern) == pytest.approx(14.41, abs=0.02)
    # substituent bonds: the chair's, turned with it (the stern's axial leans by the turn, the bow's mirrors it)
    turn = math.degrees(math.atan2(-f.axial[3][0], -f.axial[3][1]))
    assert abs(turn) == pytest.approx(15.88, abs=0.05)
    assert f.axial[0] == pytest.approx((-f.axial[3][0], f.axial[3][1]))


def test_boat_front_bow_bond_is_in_front():
    p, mol = _prep("C1CCCCC1", boat=True)
    from chem_svg_cdxml.draw_mol import Drawer
    d = Drawer(mol, PRESET)
    cross = d.crossings()
    assert len(cross) == 1
    front, rear = (mol.bonds[i] for i in cross[0])
    zs = {i: mol.atoms[i].z for i in range(len(mol.atoms))}
    assert (zs[front.a] + zs[front.b]) / 2 > (zs[rear.a] + zs[rear.b]) / 2


@pytest.mark.parametrize("smi, n_axial", [("C[C@H]1CC[C@@H](C)CC1", {0, 2}), ("C[C@H]1CC[C@H](C)CC1", {1})])
def test_boat_1_4_dimethyl(smi, n_axial):
    """cis-1,4: both flagpole or both bowsprit; trans-1,4: one of each (the boat's axial bonds lean
    with the turned chair, so they are counted from the placement, not by direction)."""
    _, _, pl = chair.layout(chem.parse_smiles(smi), PRESET.chair, BL, boat=True)
    assert len(pl.axial) in n_axial


def _axial_mmff(smi):
    """Substituents axial in the MMFF minimum of 60 conformers (bond within ~37° of its ring's normal)."""
    m = Chem.MolFromSmiles(smi)
    mh = Chem.AddHs(m)
    ids = AllChem.EmbedMultipleConfs(mh, 60, randomSeed=5)
    res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=2000)
    x = mh.GetConformer(ids[min(range(len(ids)), key=lambda k: res[k][1])]).GetPositions()
    rings = [list(r) for r in m.GetRingInfo().AtomRings()]
    out = set()
    for r in rings:
        c = x[r].mean(0)
        n = np.linalg.svd(x[r] - c)[2][2]
        for i in r:
            for nb in mh.GetAtomWithIdx(i).GetNeighbors():
                s = nb.GetIdx()
                if s < m.GetNumAtoms() and not any(s in rr for rr in rings):
                    v = (x[s] - x[i]) / np.linalg.norm(x[s] - x[i])
                    if abs(v @ n) > 0.8:
                        out.add(s)
    return out


@pytest.mark.parametrize("smi", [
    "C[C@]12CC[C@H](O)C[C@@H]1CCCC2", "C[C@]12CC[C@@H](O)C[C@@H]1CCCC2",  # 10-Me, both 3-epimers
    "O[C@@H]1CC[C@@H]2CCCC[C@H]2C1", "O[C@H]1CC[C@@H]2CCCC[C@H]2C1",      # trans-2-decalols
    "C[C@@H]1CC[C@@H]2C[C@H](O)CC[C@H]2C1", "C[C@H]1CC[C@@H]2C[C@@H](O)CC[C@H]2C1",  # one group per ring
    "CC(C)(C)[C@H]1CC[C@]2(CC1)CC[C@@H](C)CC2", "CC(C)(C)[C@H]1CC[C@@]2(CC1)CC[C@H](C)CC2",  # spiro[5.5]
])
def test_axial_groups_match_the_mmff_minimum(smi):
    """The second ring's face sense comes from the shared atoms (chair._calibrated_sigma): a template
    turned 180° looks the same with its up flags inverted."""
    assert _axial(smi) == _axial_mmff(smi)


def test_trans_fusion_is_never_diaxial():
    mol = chem.parse_smiles(TRANS)
    host, second = chair._rings_of(mol, 6)
    for pl in chair.system_candidates(mol, PRESET.chair, host, second, BL, set(), set()):
        first = [j for i in host if i in second for j in chair.substituents(mol, host)[i] if j in second]
        assert not all(math.dist(pl.pts[j], pl.pts[i]) and abs(pl.pts[j][0] - pl.pts[i][0]) < 0.05
                       for i in host if i in second for j in first if mol.GetBondBetweenAtoms(i, j))


def test_rings_option_names_the_pair():
    smi = "[CH2:1]1[CH2:2][CH2:3][C@H:4]2[CH2:7][CH2:8][CH2:9][CH2:10][C@@H:5]2[CH2:6]1"
    p, _ = _prep(smi, rings=[[1, 2, 3, 4, 5, 6], [4, 7, 8, 9, 10, 5]])
    assert len(p.geometric_stereo) == 10


@pytest.mark.skipif(not REF.exists(), reason="ChemDraw references (reference_renders/) are local only")
@pytest.mark.parametrize("k, smi, kw, tol", [(0, TRANS, {}, 0.05), (1, CIS, {}, 0.3), (2, SPIRO5, {}, 0.45)])
def test_rings_vs_chair_2_x1_0(k, smi, kw, tol):
    """trans-decalin is ChemDraw's template (exact); cis-decalin and the spiro pentagon were drawn by
    hand, so our rules are held to the drawing loosely (style-spec.md §14.3)."""
    import measure_refs as mr
    doc = mr.load("chair_2_x1.0")
    frags = {}
    for a in doc.atoms.values():
        frags.setdefault(a.frag, []).append(a.p)
    ref = list(frags.values())[k]
    _, mol = _prep(smi, **kw)
    ours = [a.p for a in mol.atoms]
    best = min(max(min(math.dist((q[0] + r0[0] - o[0], q[1] + r0[1] - o[1]), r) for r in ref) for q in ours)
               for r0 in ref for o in ours)
    assert best < tol
