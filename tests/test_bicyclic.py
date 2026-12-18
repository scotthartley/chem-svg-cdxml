"""Bridged bicyclic cages on ChemDraw's templates (bicyclic.py, style-spec.md §23).

templates/bicyclic/ holds bicyclic_x1.0's drawings (scripts/cdxml_to_molfile.py, committed): laid out
from their graphs alone, each comes back on ChemDraw's positions within 0.1 pt, with ChemDraw's front
bond at the crossing.
"""

import json
import math
from pathlib import Path

import pytest
from rdkit import Chem

from chem_svg_cdxml import bicyclic, chem
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.geometry import screen_dir, segments_cross
from chem_svg_cdxml.preset import load_preset

TEMPLATES = Path(__file__).resolve().parents[1] / "templates" / "bicyclic"
PRESET = load_preset("acs1996")
P = PRESET.bicyclic
BL = PRESET.lengths.bond_length
PT = BL / 1.5  # pt per layout unit (1.5 A per bond length), both ours and the template molfiles'
# bicyclic_x1.0's fragments: 1-7 the perspective views (norbornane, [2.2.2], [3.2.1], [3.3.1], tropane,
# camphor, quinuclidine), 8-10 the flat ones (norbornane, [2.2.2], quinuclidine)
FLAT = {8, 9, 10}


def _template(n: int):
    path = TEMPLATES / f"bicyclic_x1.0__{n}.mol"
    mol = Chem.MolFromMolBlock(path.read_text(), removeHs=False)
    conf = mol.GetConformer()
    ref = [(conf.GetAtomPosition(i).x * PT, -conf.GetAtomPosition(i).y * PT) for i in range(mol.GetNumAtoms())]
    ids = json.loads(path.with_suffix(".ids.json").read_text())
    front = path.with_suffix(".front.json")
    pairs = [tuple(ids.index(a) for a in p) for p in json.loads(front.read_text())] if front.exists() else []
    return mol, ref, pairs


def _ours(mol, view):
    m, z, c = bicyclic.layout(Chem.Mol(mol), P, BL, view)
    conf = m.GetConformer()
    return [(conf.GetAtomPosition(i).x * PT, -conf.GetAtomPosition(i).y * PT) for i in range(m.GetNumAtoms())], z, c


@pytest.mark.parametrize("n", range(1, 11))
def test_reference_drawings_come_back(n):
    """The layout of each drawing's graph puts the cage where ChemDraw has it, up to a translation and
    the perspective scale (bicyclic.scale: the foreshortened bond at the bond length), its substituents
    (camphor, tropane) at ChemDraw's bonds from their cage atoms (full length), and the same bond in
    front at the crossing."""
    mol, ref, front = _template(n)
    view = "flat" if n in FLAT else "perspective"
    ours, z, c = _ours(mol, view)
    k = bicyclic.scale(P, view)
    cage = c.atoms
    # undo the scale about the cage's centroid, substituents riding on their cage atoms
    cx = tuple(sum(ours[i][j] for i in cage) / len(cage) for j in (0, 1))
    shift = {i: ((ours[i][0] - cx[0]) / k + cx[0] - ours[i][0], (ours[i][1] - cx[1]) / k + cx[1] - ours[i][1])
             for i in cage}
    for i in range(len(ours)):
        if i not in shift:
            hub = next(j for j in cage if mol.GetBondBetweenAtoms(i, j) is not None)
            shift[i] = shift[hub]
    ours = [(ours[i][0] + shift[i][0], ours[i][1] + shift[i][1]) for i in range(len(ours))]
    # the cage may sit on the template by another symmetry of the cage: compare as point sets, centroids aligned
    d = tuple(sum(p[k] for p in ref) / len(ref) - sum(q[k] for q in ours) / len(ours) for k in (0, 1))
    moved = [(x + d[0], y + d[1]) for x, y in ours]
    for p in ref:
        assert min(math.dist(p, q) for q in moved) < 0.1, (n, p)
    near = {k: min(range(len(moved)), key=lambda q: math.dist(p, moved[q])) for k, p in enumerate(ref)}
    for i, j in front:  # ChemDraw's front bond: ours (the atoms on its ends) is nearer than the bond it crosses
        a, b = near[i], near[j]
        assert mol.GetBondBetweenAtoms(a, b) is not None, n
        zf = (z[a] + z[b]) / 2
        for r in mol.GetBonds():
            x, y = r.GetBeginAtomIdx(), r.GetEndAtomIdx()
            if not {x, y} & {a, b} and segments_cross(moved[a], moved[b], moved[x], moved[y]):
                assert zf > (z[x] + z[y]) / 2, n


def test_exo_endo_from_the_smiles_stereo():
    """2-Norbornanol: of C2's two slots, the exo OH takes the one leaning toward C7 on every placement;
    the endo OH never does (it takes the other, leaning toward C5-C6 under the cage, or the bisector
    where its 3D bond projects nearer that)."""
    for smiles, kind in (("O[C@@H]1C[C@@H]2CC[C@H]1C2", "endo"), ("O[C@H]1C[C@@H]2CC[C@H]1C2", "exo")):
        mol = Chem.MolFromSmiles(smiles)
        c = bicyclic.find(mol)
        t = P.template(c.lengths, "perspective")
        x = next(b for b in c.bridges if 1 not in b and len(b) == 2)
        y = c.bridges[2]
        for pl in bicyclic.placements(mol, c, t, P, BL, bicyclic.embed(mol)):
            mid = bicyclic._bisector(pl.pts[1], [pl.pts[n.GetIdx()] for n in mol.GetAtomWithIdx(1).GetNeighbors()
                                                 if n.GetIdx() in c.atoms])

            def lean(q):
                return (sum(math.dist(q, pl.pts[k]) for k in x) / len(x) - sum(math.dist(q, pl.pts[k]) for k in y) / len(y))
            ends = []
            for dd in (mid + P.geminal_deg / 2, mid - P.geminal_deg / 2):
                u = screen_dir(dd)
                ends.append((pl.pts[1][0] + u[0] * BL, pl.pts[1][1] + u[1] * BL))
            toward_y = max(ends, key=lean)
            assert (math.dist(pl.pts[0], toward_y) < 0.01) == (kind == "exo"), (kind, pl.order)


def test_cocaine_ester_axial_benzoate_equatorial():
    """Cocaine's piperidine is a chair on the [3.2.1] template: the 2β-CO2Me on the chair template's axial
    bond, the 3β-OBz equatorial, along the ring bond one removed (user, 2026-12-15)."""
    mol = Chem.MolFromSmiles("CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)c1ccccc1)C(=O)OC")
    m, _, c = bicyclic.layout(mol, P, BL, chair=PRESET.chair)
    conf = m.GetConformer()
    pt = {i: (conf.GetAtomPosition(i).x, -conf.GetAtomPosition(i).y) for i in range(m.GetNumAtoms())}
    pl = bicyclic.CagePlacement(c.placed, c.mirror, {i: (pt[i][0] * PT, pt[i][1] * PT) for i in c.atoms})
    dirs = bicyclic.chair_dirs(c, pl, PRESET.chair, bicyclic.scale(P, "perspective") * BL)

    def along(i, j, u):
        d = (pt[j][0] - pt[i][0], pt[j][1] - pt[i][1])
        return (d[0] * u[0] + d[1] * u[1]) / math.hypot(*d)
    assert along(6, 18, dirs[6][0]) > 0.999  # C2 -> ester C: axial
    assert along(7, 9, dirs[7][1]) > 0.999  # C3 -> O: equatorial


def test_enantiomers_are_mirror_images():
    """(1R)- and (1S)-camphor: the drawing of one is the other's mirror image (x negated)."""
    out = []
    for smi in ("CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", "CC1(C)[C@H]2CC[C@]1(C)C(=O)C2"):
        m, _, _ = bicyclic.layout(Chem.MolFromSmiles(smi), P, BL)
        conf = m.GetConformer()
        pts = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(m.GetNumAtoms())]
        cx = sum(x for x, _ in pts) / len(pts)
        cy = sum(y for _, y in pts) / len(pts)
        out.append([(round(x - cx, 2), round(y - cy, 2)) for x, y in pts])
    assert out[0] != out[1]
    assert sorted((-x, y) for x, y in out[0]) == sorted(out[1]) or \
        max(min(math.dist((-x, y), q) for q in out[1]) for x, y in out[0]) < 0.01


@pytest.mark.parametrize("smiles", ["CC1=CCC2CC1C2(C)C",  # α-pinene: [3.1.1], no template
                                    "C1C2CC3CC1CC(C2)C3",  # adamantane: tricyclic
                                    "C1CCC2CCCCC2C1"])  # decalin: fused, not bridged
def test_no_template_no_cage(smiles):
    assert bicyclic.layout(Chem.MolFromSmiles(smiles), P, BL) is None


def test_flat_view_refusals():
    with pytest.raises(ValueError, match="no flat view"):
        bicyclic.layout(Chem.MolFromSmiles("C1CC2CCC(C1)C2"), P, BL, "flat")
    with pytest.raises(ValueError, match="carries substituents"):
        bicyclic.layout(Chem.MolFromSmiles("CC1(C)C2CCC1(C)C(=O)C2"), P, BL, "flat")


def test_flat_norbornane_bridge_is_wedged():
    """Flat norbornane (bicyclic_x1.0 fragment 8): both bridge bonds wedges, narrow at the bridgeheads."""
    m = chem.from_smiles("C1CC2CCC1C2", "n", BL, bicyclic="flat", preset=PRESET)
    wedges = [b for b in m.bonds if b.stereo == "wedge"]
    assert len(wedges) == 2
    bridge = {i for b in wedges for i in (b.a, b.b)} - {b.a for b in wedges}
    assert len(bridge) == 1 and all(b.b in bridge for b in wedges)


def test_bicyclic_false_keeps_rdkit():
    m = chem.from_smiles("C1CC2CCC1C2", "n", BL)
    assert m.cage is None
    m = chem.from_smiles("C1CC2CCC1C2", "n", BL, bicyclic="perspective", preset=PRESET)
    assert m.cage == "bicyclo[2.2.1]"


def test_label_hides_the_bond_behind_it():
    """Quinuclidine: the rear bond passing under the N (bicyclic_x1.0 draws it through) stops at the
    N's clip on both sides (draw_mol.label_cut)."""
    m = chem.from_smiles("C1CN2CCC1CC2", "q", BL, bicyclic="perspective", preset=PRESET)
    d = Drawer(m, PRESET)
    geoms = {b.idx: d.bond_geometry(b) for b in m.bonds}
    d.apply_crossings(geoms)
    n = next(i for i, a in enumerate(m.atoms) if a.element == "N")
    cut = [bi for bi, g in geoms.items() if any(c.front == -2 for c in g.cuts)]
    assert len(cut) == 1
    b = m.bonds[cut[0]]
    assert n not in (b.a, b.b) and (m.atoms[b.a].z + m.atoms[b.b].z) / 2 < m.atoms[n].z


def test_sharp_cage_corner_keeps_its_full_miter():
    """A 23 deg join (norbornane's left corner in perspective) is drawn to its miter tip, as ChemDraw
    draws it (bicyclic_x1.0 re-save, 2026-12-15: the fragment box 1.43 pt beyond the atom): the SVG
    raises stroke-miterlimit past the default 4, and the ink box counts the tip."""
    from chem_svg_cdxml.scene import Polyline
    from chem_svg_cdxml.svg_writer import _element
    v = (100.50, 141.46)
    line = Polyline([(112.97, 134.26), v, (111.22, 140.14)], 0.6)
    assert 4 < line.max_miter() < 10
    assert line.ink_bbox()[0] == pytest.approx(99.07, abs=0.01)
    assert 'stroke-miterlimit="10"' in _element(line, 0, 0, "")[0]
    blunt = Polyline([(0, 0), (10, 0), (15, 8.66)], 0.6)  # 120 deg ring angle: the default limit is enough
    assert "stroke-miterlimit" not in _element(blunt, 0, 0, "")[0]


EXO_ADDUCT = "O1[C@@H]2C=C[C@H]1[C@@H]1C(=O)OC(=O)[C@@H]12"  # furan + maleic anhydride, exo
ENDO_ADDUCT = "O1[C@@H]2C=C[C@H]1[C@H]1C(=O)OC(=O)[C@H]12"


def test_cage_with_a_fused_ring_is_found():
    """A Diels–Alder adduct of a cyclic dienophile: the [2.2.1] cage with the anhydride fused on a
    bridge bond (M5 r7 diels_alder); a tricycle of other shapes is still no cage."""
    c = bicyclic.find(Chem.MolFromSmiles(EXO_ADDUCT))
    assert c is not None and c.lengths == (2, 2, 1) and len(c.fused) == 1 and len(c.fused[0]) == 5
    assert bicyclic.find(Chem.MolFromSmiles("C1C2CC3CC1CC(C2)C3")) is None  # adamantane


@pytest.mark.parametrize("smiles, mark", [(EXO_ADDUCT, "wedge"), (ENDO_ADDUCT, "hash")])
def test_fused_cage_drawn_flat_exo_endo_by_its_wedges(smiles, mark):
    """The cage with a fused ring takes the flat view whatever the spec asks (user, 2026-12-18): the
    hexagon, the O bridge wedged toward the viewer, the anhydride a regular pentagon on a hexagon
    edge. Its bonds off the cage are wedged with the bridge when exo (on the bridge's side), hashed
    when endo."""
    m = chem.from_smiles(smiles, "a", BL, bicyclic="perspective", preset=PRESET)
    assert m.cage == "bicyclo[2.2.1]" and "flat view" in m.chair_summary
    bridge = [b for b in m.bonds if b.stereo == "wedge" and m.atoms[b.b].element == "O"]  # the template's, wide at the O
    assert len(bridge) == 2
    ring = [b for b in m.bonds if b.stereo is not None and b not in bridge]
    assert len(ring) == 2 and all(b.stereo == mark for b in ring)
    for b in m.bonds:  # every bond at the bond length: the pentagon regular, on the hexagon's edge
        pa, pb = m.atoms[b.a], m.atoms[b.b]
        assert math.dist((pa.x, pa.y), (pb.x, pb.y)) == pytest.approx(BL, abs=0.05)


def test_wedge_onto_a_carbonyl_carbon_ends_in_one_straight_cut():
    """A wedge wide at the anhydride's C(=O) ends in one straight cut across the ring C–O bond, through the
    atom: the C=O gives no corner (the user's ChemDraw drawing of this adduct, 2026-12-18: corners within
    0.01 pt of ours). It used to take a corner off the C=O's edge, a fishtail."""
    m = chem.from_smiles(EXO_ADDUCT, "a", BL, bicyclic="perspective", preset=PRESET)
    d = Drawer(m, PRESET)
    wedges = [b for b in m.bonds if b.stereo == "wedge" and m.atoms[b.b].element == "C"]
    assert len(wedges) == 2
    for b in wedges:
        poly = d.bond_geometry(b).polygon
        c0, mid, c1 = poly[-4:-1]  # the wide end: corner, the atom, corner
        assert mid == pytest.approx((m.atoms[b.b].x, m.atoms[b.b].y), abs=1e-6)
        cross = (mid[0] - c0[0]) * (c1[1] - c0[1]) - (mid[1] - c0[1]) * (c1[0] - c0[0])
        assert abs(cross) / math.dist(c0, c1) < 0.01  # the atom on the corners' line


def test_fused_ring_stays_off_the_inner_bridge():
    """Bicyclo[2.2.2] (cyclohexadiene + maleic anhydride): of three two-atom bridges, the one carrying
    the fused ring goes on the hexagon, not inside it."""
    m = chem.from_smiles("C1C[C@@H]2C=C[C@H]1[C@@H]1C(=O)OC(=O)[C@@H]12", "a", BL, bicyclic="perspective", preset=PRESET)
    assert m.cage == "bicyclo[2.2.2]" and "flat view" in m.chair_summary
