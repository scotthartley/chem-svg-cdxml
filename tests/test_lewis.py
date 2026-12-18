"""Lewis structures (`lewis:` on a species): lattice layout, labels, lone pairs, bond electrons."""

import math

import pytest
import yaml

from chem_svg_cdxml import chem, lewis
from chem_svg_cdxml.draw_mol import Drawer, element_x
from chem_svg_cdxml.fontmetrics import load_face
from chem_svg_cdxml.label_checks import check_lewis
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import Circle, Group, Polyline
from chem_svg_cdxml.spec import Spec

PRESET = load_preset("acs1996")
L = PRESET.lewis.bond_length
SHARED = ["ClC(Cl)(Cl)Cl", "CO", "O", "O=C=O", "C#N", "N#N", "[NH4+]", "[C-]#N", "[N]=O", "CC(=O)O",
          "[OH3+]", "[O-][N+](=O)[O-]"]


def mol(smiles, mode="shared", geometry="vsepr", shapes=None, **kw):
    return chem.from_smiles(smiles, "m", L, lewis=mode, lewis_geometry=geometry, lewis_shapes=shapes, **kw)


def drawer(smiles, mode="shared", preset=PRESET, geometry="vsepr", shapes=None, **kw):
    return Drawer(chem.from_smiles(smiles, "m", preset.lewis.bond_length, lewis=mode, lewis_geometry=geometry,
                                   lewis_shapes=shapes, **kw), preset)


# --------------------------------------------------------------------------- layout


@pytest.mark.parametrize("smiles", SHARED)
def test_bonds_on_the_lattice(smiles):
    m = mol(smiles, geometry="lattice")
    for b in m.bonds:
        dx, dy = (abs(m.atoms[b.b].x - m.atoms[b.a].x), abs(m.atoms[b.b].y - m.atoms[b.a].y))
        assert min(dx, dy) == pytest.approx(0, abs=1e-6)
        assert max(dx, dy) == pytest.approx(L, abs=1e-6)
    pts = [a.p for a in m.atoms]
    assert len({(round(x, 3), round(y, 3)) for x, y in pts}) == len(pts)


@pytest.mark.parametrize("smiles", ["ClC(Cl)(Cl)Cl", "CO", "O", "O=C=O", "C#N", "[NH4+]", "[O-][N+](=O)[O-]"])
def test_no_unbonded_neighbors_where_avoidable(smiles):
    m = mol(smiles)
    bonded = {frozenset((b.a, b.b)) for b in m.bonds}
    for a in m.atoms:
        for o in m.atoms[a.idx + 1:]:
            if abs(math.dist(a.p, o.p) - L) < 1e-6:
                assert frozenset((a.idx, o.idx)) in bonded, smiles


def test_acetic_acid_keeps_one_unavoidable_contact_and_its_lone_pairs_avoid_it():
    m = mol("CC(=O)O", geometry="lattice")
    bonded = {frozenset((b.a, b.b)) for b in m.bonds}
    close = [(a.idx, o.idx) for a in m.atoms for o in m.atoms[a.idx + 1:]
             if abs(math.dist(a.p, o.p) - L) < 1e-6 and frozenset((a.idx, o.idx)) not in bonded]
    assert len(close) == 1
    d = Drawer(m, PRESET)
    for i, j in close:
        for ds in d.dot_sets().get(i, []) + d.dot_sets().get(j, []):
            other = j if ds.atom == i else i
            toward = ((m.atoms[other].x - m.atoms[ds.atom].x) / L, (m.atoms[other].y - m.atoms[ds.atom].y) / L)
            assert ds.direction[0] * toward[0] + ds.direction[1] * toward[1] < 0.5


def test_methanol_is_straight():
    m = mol("CO")
    c, o = m.atoms[0], m.atoms[1]
    h_o = next(a for a in m.atoms if a.element == "H" and any(b.other(a.idx) == 1 for _, b in m.neighbors(a.idx)))
    assert c.y == o.y == h_o.y
    h_c = [a for a in m.atoms if a.element == "H" and a is not h_o]
    assert sorted((round(a.x - c.x, 3), round(a.y - c.y, 3)) for a in h_c) == sorted([(-L, 0), (0, -L), (0, L)])


@pytest.mark.parametrize("smiles", ["O", "O=C=O"])
def test_linear_triatomics(smiles):
    assert len({round(a.y, 6) for a in mol(smiles).atoms}) == 1


def test_ccl4_is_a_cross():
    m = mol("ClC(Cl)(Cl)Cl")
    c = m.atoms[1]
    assert sorted((round(a.x - c.x), round(a.y - c.y)) for a in m.atoms if a.element == "Cl") == \
        sorted([(round(L), 0), (-round(L), 0), (0, round(L)), (0, -round(L))])


@pytest.mark.parametrize("smiles,msg,geometry", [
    ("C1CC1", "rings are not supported", "vsepr"), ("ClP(Cl)(Cl)(Cl)Cl", "has 5 neighbors", "lattice"),
    ("CC(C)(C)C", "no layout keeps every atom apart", "vsepr"), ("CC(C)(C)C", "no layout", "lattice")])
def test_layout_errors(smiles, msg, geometry):
    with pytest.raises(ValueError, match=msg):
        mol(smiles, geometry=geometry)


# --------------------------------------------------------------------------- labels and lone pairs


@pytest.mark.parametrize("smiles", SHARED)
def test_every_atom_labeled_without_h_runs(smiles):
    d = drawer(smiles)
    assert set(d.labels) == set(range(len(d.mol.atoms)))
    assert all(a.num_h == 0 for a in d.mol.atoms)
    assert all(r.text in ("C", "H", "N", "O", "Cl") for lab in d.labels.values() for r in lab.runs)


@pytest.mark.parametrize("smiles", SHARED)
def test_every_lone_pair_drawn(smiles):
    d = drawer(smiles)
    for a in d.mol.atoms:
        sets = d.dot_sets().get(a.idx, [])
        assert sum(ds.kind == "pair" for ds in sets) == a.lone_pairs
        assert sum(ds.kind == "radical" for ds in sets) == a.radicals


def test_lone_pair_counts():
    assert mol("O").atoms[0].lone_pairs == 2
    assert [a.lone_pairs for a in mol("ClC(Cl)(Cl)Cl").atoms if a.element == "Cl"] == [3, 3, 3, 3]


# --------------------------------------------------------------------------- shared pairs


def _u(fr, p):
    return (p[0] - fr.o[0]) * fr.u[0] + (p[1] - fr.o[1]) * fr.u[1]


def _v(fr, p):
    return (p[0] - fr.o[0]) * fr.n[0] + (p[1] - fr.o[1]) * fr.n[1]


@pytest.mark.parametrize("smiles", SHARED)
def test_shared_columns(smiles):
    d = drawer(smiles)
    lp = PRESET.lone_pair
    for ds in d.lewis_dot_sets():
        b = d.mol.bonds[ds.bond]
        fr, u0, u1 = d.bond_gap(b)
        us = sorted({round(_u(fr, p), 6) for p in ds.dots})
        assert len(us) == b.order and len(ds.dots) == 2 * b.order
        assert all(abs(abs(_v(fr, p)) - lp.dot_spacing / 2) < 1e-9 for p in ds.dots)  # across the bond
        assert all(math.isclose(y - x, lp.dot_spacing) for x, y in zip(us, us[1:]))
        assert (us[0] + us[-1]) / 2 == pytest.approx((u0 + u1) / 2)  # centered between the ink boxes


@pytest.mark.parametrize("name", ["acs1996", "acs1996_x0.8", "acs1996_x0.6"])
@pytest.mark.parametrize("smiles", SHARED)
def test_shared_pairs_farther_out_than_lone_pairs(name, smiles):
    """The distinctness rule: a shared dot is farther from each label than that atom's lone pairs."""
    preset = load_preset(name)
    d = drawer(smiles, preset=preset)
    lp = preset.lone_pair
    assert check_lewis("m", d) == []
    for ds in d.lewis_dot_sets():
        b = d.mol.bonds[ds.bond]
        fr, u0, u1 = d.bond_gap(b)
        near = min(min(_u(fr, p) - u0, u1 - _u(fr, p)) for p in ds.dots) - lp.dot_radius
        assert near >= 2 * lp.gap - 1e-9
        assert near > lp.gap


@pytest.mark.parametrize("name", ["acs1996", "acs1996_x0.8", "acs1996_x0.6"])
def test_bond_length_is_the_smallest_that_fits(name):
    """lewis.bond_length (preset comment): the smallest 0.5 pt value where three columns fit between
    two Cl or Br labels (first letter centered on both atoms) with 2 x lone_pair.gap to each box."""
    p = load_preset(name)
    face, size, lp = load_face("Regular"), p.text.label_size, p.lone_pair
    need = 0.0
    for el in ("Cl", "Br"):
        b = face.text_ink_bounds(el, size)
        ex = element_x(face, el, size, "right")
        need = max(need, (ex + b[2]) - (ex + b[0]) + 2 * lp.dot_spacing + 2 * lp.dot_radius + 4 * lp.gap)
    assert p.lewis.bond_length == math.ceil(2 * need) / 2


# --------------------------------------------------------------------------- assigned electrons


def owned(d):
    """atom index -> electrons it owns: lone pairs, radicals and assigned bond electrons."""
    out = {a.idx: 2 * a.lone_pairs + a.radicals for a in d.mol.atoms}
    for ds in d.lewis_dot_sets():
        out[ds.atom] += len(ds.dots)
    return out


def valence(el):
    from rdkit import Chem
    return Chem.GetPeriodicTable().GetNOuterElecs(el)


@pytest.mark.parametrize("mode", ["formal_charge", "oxidation_state"])
def test_assigned_keeps_label_positions(mode):
    for smiles in ("O=C=O", "C#N", "CO"):
        a, b = drawer(smiles), drawer(smiles, mode)
        assert [x.elem_origin for x in a.labels.values()] == [x.elem_origin for x in b.labels.values()]


@pytest.mark.parametrize("smiles", ["O=C=O", "C#N", "[NH4+]", "[C-]#N", "[N]=O"])
def test_formal_charge_counts(smiles):
    d = drawer(smiles, "formal_charge")
    e = owned(d)
    assert check_lewis("m", d) == []
    for a in d.mol.atoms:
        assert valence(a.element) - e[a.idx] == a.charge, (smiles, a.element)


def test_oxidation_states():
    d = drawer("CO", "oxidation_state")
    e = owned(d)
    assert check_lewis("m", d) == []
    states = {(a.element, valence(a.element) - e[a.idx]) for a in d.mol.atoms}
    assert states == {("C", -2), ("O", -2), ("H", 1)}
    d = drawer("O=C=O", "oxidation_state")
    assert valence("C") - owned(d)[1] == 4


def test_assigned_columns_pack_from_the_owner():
    d = drawer("C#N", "formal_charge")
    lp = PRESET.lone_pair
    cn = next(b for b in d.mol.bonds if b.order == 3)
    fr, u0, u1 = d.bond_gap(cn)
    for ds in (s for s in d.lewis_dot_sets() if s.bond == cn.idx):
        edge, sgn = (u0, 1) if ds.atom == cn.a else (u1, -1)
        offs = sorted(round(sgn * (_u(fr, p) - edge), 6) for p in ds.dots)
        first = lp.gap + lp.dot_radius
        assert offs == pytest.approx([first, first, first + lp.dot_spacing])  # a pair, then one dot on the axis


# --------------------------------------------------------------------------- spec and SVG


def test_svg_groups_and_no_bond_lines():
    g = drawer("O=C=O").draw("co2")
    ids = {c.id for c in g.children}
    assert "species-co2-bonding-pairs" in ids and "species-co2-bonds" not in ids
    assert not [x for x in g.leaves() if isinstance(x, Polyline)]
    g = drawer("O=C=O", "formal_charge").draw("co2")
    grp = next(c for c in g.children if c.id == "species-co2-bond-electrons")
    assert isinstance(grp, Group) and all(isinstance(c, Circle) for c in grp.children)


def _spec(**sp):
    return Spec.model_validate({"species": {"x": {"smiles": "O=C=O", **sp}}})


def test_spec_lewis_true_means_shared():
    assert _spec(lewis=True).species["x"].lewis_mode == "shared"
    assert _spec(lewis={"electrons": "oxidation_state"}).species["x"].lewis_mode == "oxidation_state"
    assert _spec(lewis=False).species["x"].lewis_mode is None


@pytest.mark.parametrize("extra,msg", [
    ({"show_carbons": "terminal"}, "lewis can't be combined with show_carbons"),
    ({"show_lone_pairs": [1]}, "lewis can't be combined with show_lone_pairs"),
    ({"abbreviate": ["OMe"]}, "lewis can't be combined with abbreviate"),
    ({"orientation": {"rotate": 45}}, "multiple of 90"),
])
def test_spec_lewis_conflicts(extra, msg):
    with pytest.raises(ValueError, match=msg):
        _spec(lewis=True, **extra)


def test_spec_lewis_rotate_and_flip_ok():
    _spec(lewis=True, orientation={"rotate": 90, "flip_h": True})


def test_spec_lewis_not_in_schemes():
    with pytest.raises(ValueError, match="lewis species are drawn only as single species"):
        Spec.model_validate(yaml.safe_load("""
species:
  a: {smiles: "O", lewis: true}
  b: {smiles: "[OH-]"}
steps: [{from: a, to: b}]
"""))


# --------------------------------------------------------------------------- bonds: lines


def lines_drawer(smiles, preset=PRESET):
    return Drawer(chem.from_smiles(smiles, "m", preset.lewis.bond_length, lewis="shared", lewis_lines=True), preset)


@pytest.mark.parametrize("smiles", SHARED)
def test_lines_draw_bonds_not_shared_pairs(smiles):
    """bonds: lines keeps the dots layout and lone pairs, draws each bond as lines and no shared pair."""
    d, dots = lines_drawer(smiles), drawer(smiles)
    assert d.lewis_dot_sets() == []
    assert [a.p for a in d.mol.atoms] == [a.p for a in dots.mol.atoms]
    assert d.dot_sets() == dots.dot_sets()
    g = {c.id.rsplit("-", 1)[-1]: c for c in d.draw("m").children}
    assert "bonds" in g and "bonding" not in "".join(g)
    assert check_lewis("m", d) == []


def test_lines_need_shared_electrons():
    with pytest.raises(ValueError, match="bonds: lines"):
        Spec.model_validate(yaml.safe_load(
            'preset: acs1996\nspecies: {co2: {smiles: "O=C=O", lewis: {electrons: formal_charge, bonds: lines}}}'))


# --------------------------------------------------------------------------- VSEPR geometry (2026-11-30)


def _bond_angles(m, center):
    """Directions (degrees, y up) from atom `center` to its neighbors, sorted."""
    c = m.atoms[center]
    return sorted(round(math.degrees(math.atan2(-(m.atoms[j].y - c.y), m.atoms[j].x - c.x)) % 360, 3)
                  for j, _ in m.neighbors(center))


def _pair_angles(d, i, kind="pair"):
    return sorted(round(math.degrees(math.atan2(-ds.direction[1], ds.direction[0])) % 360, 3) % 360
                  for ds in d.dot_sets().get(i, []) if ds.kind == kind)


def _center(m, element):
    return next(a.idx for a in m.atoms if a.element == element and m.degree(a.idx) >= 2)


@pytest.mark.parametrize("smiles,element,shape,bonds", [
    ("[O-][N+](=O)[O-]", "N", "trigonal", [90, 210, 330]),
    ("C=O", "C", "trigonal", [90, 210, 330]),
    ("FB(F)F", "B", "trigonal", [90, 210, 330]),
    ("O=S=O", "S", "bent", [210, 330]),
    ("ClP(Cl)(Cl)(Cl)Cl", "P", "tbp", [30, 90, 180, 270, 330]),
    ("FS(F)(F)F", "S", "tbp", [30, 90, 270, 330]),
    ("F[Xe]F", "Xe", "tbp", [90, 270]),
    ("FS(F)(F)(F)(F)F", "S", "octahedral", [30, 90, 150, 210, 270, 330]),
    ("F[Xe](F)(F)F", "Xe", "octahedral", [30, 150, 210, 330]),
    ("O=C=O", "C", "linear", [0, 180]),
    ("O", "O", "square", [0, 180]),
])
def test_default_shapes(smiles, element, shape, bonds):
    m = mol(smiles)
    i = _center(m, element)
    assert m.atoms[i].lewis_shape == shape
    assert _bond_angles(m, i) == bonds


def test_formaldehyde_carbonyl_up():
    m = mol("C=O")
    c, o = m.atoms[0], m.atoms[1]
    assert o.x == pytest.approx(c.x) and o.y < c.y


@pytest.mark.parametrize("smiles,element,pairs", [
    ("O=S=O", "S", [90]),  # on the bisector
    ("F[Xe](F)(F)F", "Xe", [90, 270]),  # trans
    ("F[Xe]F", "Xe", [0, 150, 210]),  # three equatorial (tbp equatorial 180 / 30 / 330 turned to fit)
    ("FS(F)(F)F", "S", [180]),
])
def test_central_pairs_in_free_domains(smiles, element, pairs):
    d = drawer(smiles)
    i = _center(d.mol, element)
    got = _pair_angles(d, i)
    free = lewis.lewis_shape_domains(d.mol.atoms[i].lewis_shape, d.mol.degree(i), len(got))[1]
    assert len(got) == len(pairs) == len(free)
    # the pairs are where no bond is, and on the shape's grid
    for t in got:
        assert all(min(abs(t - b), 360 - abs(t - b)) >= 29.9 for b in _bond_angles(d.mol, i))


def test_xef2_pairs_equatorial():
    d = drawer("F[Xe]F")
    i = _center(d.mol, "Xe")
    assert _bond_angles(d.mol, i) == [90, 270]
    assert _pair_angles(d, i) == [30, 180, 330]


def test_no2_radical_on_the_bisector():
    d = drawer("[O-][N+]=O")
    i = _center(d.mol, "N")
    assert d.mol.atoms[i].lewis_shape == "bent"
    assert _pair_angles(d, i, "radical") == [90]


@pytest.mark.parametrize("smiles,shape,bonds,pairs", [
    ("[OH2:1]", "bent", [210, 330], [50, 130]),
    ("[O-][N:1]=O", "linear", [0, 180], [90]),
    ("[NH3:1]", "trigonal", [0, 120, 240], [60]),
])
def test_shape_overrides(smiles, shape, bonds, pairs):
    d = drawer(smiles, shapes={1: shape})
    i = next(a.idx for a in d.mol.atoms if a.map == 1)
    assert d.mol.atoms[i].lewis_shape == shape
    assert _bond_angles(d.mol, i) == bonds
    assert _pair_angles(d, i) == pairs


@pytest.mark.parametrize("smiles,shapes,msg", [
    ("[OH2:1]", {5: "bent"}, "no atom has map number 5"),
    ("[OH2:1]", {1: "tbp"}, r"tbp does not fit atom O \(map 1\).*it can be linear, bent, square"),
    ("[Cl:1]C", {1: "bent"}, "is terminal"),
])
def test_shape_errors(smiles, shapes, msg):
    with pytest.raises(ValueError, match=msg):
        mol(smiles, shapes=shapes)


def test_spec_lewis_options():
    sp = _spec(lewis={"shapes": {1: "bent"}}).species["x"]
    assert sp.lewis.geometry == "vsepr" and sp.lewis.shapes == {1: "bent"}
    with pytest.raises(ValueError):
        _spec(lewis={"geometry": "hexagonal"})
    with pytest.raises(ValueError):
        _spec(lewis={"shapes": {1: "pyramid"}})


@pytest.mark.parametrize("smiles", SHARED)
def test_lattice_is_the_old_layout(smiles):
    """geometry: lattice keeps every bond on the square lattice, and no atom gets a shape."""
    m = mol(smiles, geometry="lattice")
    assert all(a.lewis_shape is None for a in m.atoms)
    for b in m.bonds:
        dx, dy = abs(m.atoms[b.b].x - m.atoms[b.a].x), abs(m.atoms[b.b].y - m.atoms[b.a].y)
        assert min(dx, dy) == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("smiles", ["ClC(Cl)(Cl)Cl", "CO", "O=C=O", "C#N", "[NH4+]", "[OH3+]", "N#N"])
def test_vsepr_equals_lattice_on_axis_species(smiles):
    """Species whose shapes are all linear or square draw exactly as on the lattice."""
    a, b = drawer(smiles), drawer(smiles, geometry="lattice")
    assert [x.p for x in a.mol.atoms] == [x.p for x in b.mol.atoms]
    assert [(s.kind, s.dots) for v in a.dot_sets().values() for s in v] == \
        [(s.kind, s.dots) for v in b.dot_sets().values() for s in v]


def test_axis_dot_mid_matches_the_side_rule():
    """_dot_mid's general slide, on an axis, lands where the side rule puts a set (to 1e-6)."""
    from chem_svg_cdxml.dots import SIDES
    d = drawer("FB(F)F")
    lab = d.labels[0]
    box = lab.elem_ink_box()
    for k, v in SIDES.items():
        exact = d._dot_mid(box, v, "pair")
        tilted = (v[0] + 1e-12, v[1] + 1e-12)
        n = math.hypot(*tilted)
        slid = d._dot_mid(box, (tilted[0] / n, tilted[1] / n), "pair")
        assert math.dist(exact, slid) < 1e-6, k


@pytest.mark.parametrize("orientation", [{"rotate_deg": 90}, {"flip_h": True}, {"flip_v": True},
                                         {"rotate_deg": 270, "flip_h": True}])
@pytest.mark.parametrize("smiles,element", [("O=S=O", "S"), ("FS(F)(F)F", "S"), ("F[Xe](F)(F)F", "Xe")])
def test_rotate_and_flip_keep_the_pairs(smiles, element, orientation):
    """The pair directions turn with the drawing: they stay where no bond is, on the shape."""
    d0, d1 = drawer(smiles), drawer(smiles, **orientation)
    i = _center(d0.mol, element)
    rot = orientation.get("rotate_deg", 0)

    def move(t):  # a y-up angle through the orientation (rotate ccw, then flips)
        x, y = math.cos(math.radians(t + rot)), math.sin(math.radians(t + rot))
        x = -x if orientation.get("flip_h") else x
        y = -y if orientation.get("flip_v") else y
        return round(math.degrees(math.atan2(y, x)) % 360, 3) % 360
    assert sorted(move(t) for t in _pair_angles(d0, i)) == _pair_angles(d1, i)


def test_outer_pairs_turn_with_an_off_axis_bond():
    """User decision 2026-12-01: an outer atom on an off-axis bond takes its pairs at the bond
    direction +90 / +180 / +270 degrees."""
    d = drawer("FB(F)F")
    for i, a in enumerate(d.mol.atoms):
        if a.element != "F":
            continue
        (j, _), = d.mol.neighbors(i)
        bond = round(math.degrees(math.atan2(-(d.mol.atoms[j].y - a.y), d.mol.atoms[j].x - a.x)) % 360, 3)
        assert _pair_angles(d, i) == sorted(round((bond + k) % 360, 3) for k in (90, 180, 270))


def test_narrow_label_pairs_spread_apart():
    """I3-'s central I: the equatorial pairs at 30 and 330 degrees keep dot_spacing between them."""
    d = drawer("I[I-]I")
    sets = d.dot_sets()[1]
    gap = min(math.dist(p, q) for x in sets for y in sets if x is not y for p in x.dots for q in y.dots)
    assert gap >= PRESET.lone_pair.dot_spacing - 1e-6
    assert check_lewis("triiodide", d) == []


def _charge_angle(d, i):
    a = d.mol.atoms[i]
    p = d.charge_center(i)
    return math.degrees(math.atan2(-(p[1] - a.y), p[0] - a.x)) % 360


def test_charge_turns_with_the_pairs():
    """User review 2026-12-01: off the lattice, a sign sits between two neighboring domains (bonds,
    drawn pairs), as a lattice corner sits between two sides, on the outside of the structure:
    nitrate's O⁻ signs between the pairs away from the N, mirror images of each other (of the two
    gaps facing away, the upper one); the balanced N⁺ nearest up, to the right."""
    d = drawer("[O-][N+](=O)[O-]")
    ox = [i for i, a in enumerate(d.mol.atoms) if a.charge == -1]
    angs = {i: _charge_angle(d, i) for i in ox}
    left, right = sorted(ox, key=lambda i: d.mol.atoms[i].x)
    assert abs(angs[left] - 165) < 5 and abs(angs[right] - 15) < 5
    n = next(i for i, a in enumerate(d.mol.atoms) if a.charge == 1)
    assert abs(_charge_angle(d, n) - 30) < 5  # trigonal N⁺: between the bonds at 90 and 330
    assert check_lewis("nitrate", d) == []


def test_lattice_charge_keeps_its_corner():
    """Every domain on an axis: the measured upper-right corner, unchanged."""
    for geometry in ("vsepr", "lattice"):
        d = drawer("[NH4+]", geometry=geometry)
        n = next(i for i, a in enumerate(d.mol.atoms) if a.element == "N")
        assert d._lewis_charge_dirs(n) == []


# --------------------------------------------------------------------------- hypervalent halogens (C3)


@pytest.mark.parametrize("smiles,element,pairs,shape,bonds", [
    ("FCl(F)F", "Cl", 2, "tbp", [90, 180, 270]),  # T-shaped: the pairs equatorial
    ("FBr(F)F", "Br", 2, "tbp", [90, 180, 270]),
    ("FBr(F)(F)(F)F", "Br", 1, "octahedral", [30, 150, 210, 270, 330]),  # square pyramidal, the pair up
    ("FCl(F)(F)(F)F", "Cl", 1, "octahedral", [30, 150, 210, 270, 330]),
    ("Cl[I-](Cl)(Cl)Cl", "I", 2, "octahedral", [30, 150, 210, 330]),  # square planar, as XeF4
    ("I[I-]I", "I", 3, "tbp", [90, 270]),  # linear, three pairs equatorial
    ("FI(F)(F)(F)(F)(F)F", "I", 0, "pbp", [round((90 + k * 360 / 7) % 360, 3) for k in range(7)]),
])
def test_hypervalent_halogen_centres(smiles, element, pairs, shape, bonds):
    """Interhalogens and polyhalide ions parse as Lewis structures (RDKit allows Cl and Br one
    bond); the centre keeps 7 - charge - bonds electrons as pairs, in its VSEPR shape."""
    d = drawer(smiles)
    i = _center(d.mol, element)
    assert d.mol.atoms[i].lone_pairs == pairs
    assert d.mol.atoms[i].lewis_shape == shape
    assert _bond_angles(d.mol, i) == sorted(bonds)
    assert len(_pair_angles(d, i)) == pairs
    assert check_lewis("m", d) == []


def test_if7_pbp_domains_evenly_spaced():
    bond, free = lewis.lewis_shape_domains("pbp", 7, 0)
    assert free == [] and len(bond) == 7 and bond[0] == 90.0
    assert lewis.lewis_default_shape(6, 1) == "pbp"  # IF6-: its pair takes the top domain
    assert lewis.lewis_shape_domains("pbp", 6, 1)[1] == [90.0]
    assert lewis.lewis_default_shape(5, 2) is None  # XeF5-'s pentagonal plane: no shape
    assert not lewis.lewis_shape_fits("pbp", 6, 0)


@pytest.mark.parametrize("smiles,msg", [
    ("FCl(F)F", "Cl, 3, is greater than permitted"),  # outside a Lewis structure: RDKit's valence
    ("BrBr(Br)", "Br, 2, is greater than permitted"),
])
def test_hypervalent_halogens_only_in_lewis(smiles, msg):
    with pytest.raises(ValueError, match=msg):
        chem.parse_smiles(smiles)


@pytest.mark.parametrize("smiles,msg", [
    ("FCl(F)", "Cl, 2, is greater"),  # an odd count of nonbonding electrons: not a closed shell
    ("FCl(F)C(F)(F)(F)F", "C, 5, is greater"),  # every other atom is still checked
    ("FC(F)(F)(F)F", "C, 5, is greater"),
])
def test_hypervalent_override_does_not_loosen_other_atoms(smiles, msg):
    with pytest.raises(ValueError, match=msg):
        chem.parse_smiles(smiles, hypervalent=True)


def test_hypervalent_halogen_through_the_spec():
    spec = Spec.model_validate(yaml.safe_load('species: {clf3: {smiles: "FCl(F)F", lewis: true}}'))
    from pathlib import Path

    from chem_svg_cdxml.spec import parse_species
    mol, _ = parse_species(spec.species["clf3"], Path("."))
    assert chem.lone_pairs(mol.GetAtomWithIdx(1)) == 2


@pytest.mark.parametrize("preset", ["acs1996", "acs1996_x0.8", "acs1996_x0.6", "presentation_x1.0"])
def test_charge_off_the_pairs_of_a_crowded_centre(preset):
    """ICl4-: the first bisector (between the top pair and a bond 30 degrees off it) left the
    sign's ink on the pair at x1.0; a sign still on a dot tries the other bisectors."""
    d = drawer("Cl[I-](Cl)(Cl)Cl", preset=load_preset(preset))
    i = _center(d.mol, "I")
    assert d.charge_clearance(i, d.charge_sign(i).clash_segments(d.charge_center(i))) >= 0.0
