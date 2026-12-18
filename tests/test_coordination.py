"""Coordination geometry (coordination.py; style-spec.md §22): the spec, the slots against coord_geom_x1.0,
the lengths, chelates, turns and flips, and the refusals."""

import math

import pytest

import measure_refs as mr
from chem_svg_cdxml.coordination import FLAT, SLOTS
from cdxml_helpers import _check_structure
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.figure import render_spec, spec_cdxml
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import Spec, load_spec
from chem_svg_cdxml.species import molecules
from validate import validate

EXAMPLE = mr.REPO / "examples/m1/m1_coordination_x1.0.yaml"
PRESET = load_preset("acs1996")
L = PRESET.lengths.bond_length
# Ligand bonds: a flat shape's a bond length, a wedged shape's stretched one step by long bonds (stretch.py):
# coord_geom_x1.0's hand-stretched 1.250 is what the crowding rule gives on its own
STEREO = 1.0 + PRESET.long_bonds.step
NOT_IN_REF = {"zeise", "fe_co_4_ethylene"}  # the example's η complexes (C17): not in coord_geom_x1.0
needs_refs = pytest.mark.skipif(not (mr.REF_DIR / "coord_geom_x1.0.cdxml").exists(), reason="reference_renders/ absent")


def _mols(spec, base=mr.REPO):
    return dict(zip(spec.species, molecules(spec, base)))


@pytest.fixture(scope="module")
def example():
    return _mols(load_spec(EXAMPLE), EXAMPLE.parent)


def _species(**kw):
    return Spec.model_validate({"preset": "acs1996", "species": {"x": kw}})


def _arms(m, metal_symbol):
    """[(direction degrees ccw on screen, length / bond length, mark)] of the metal's bonds, by direction."""
    metal = next(a for a in m.atoms if a.element == metal_symbol)
    out = []
    for b in m.bonds:
        if metal.idx not in (b.a, b.b):
            continue
        o = m.atoms[b.other(metal.idx)]
        dx, dy = o.x - metal.x, -(o.y - metal.y)
        mark = b.stereo if b.stereo in ("wedge", "hash") else None
        if mark:
            assert b.a == metal.idx  # narrow at the metal
        out.append((round(math.degrees(math.atan2(dy, dx)) % 360, 2), round(math.hypot(dx, dy) / L, 3), mark))
    return sorted(out)


def test_example_validates():
    assert validate(EXAMPLE) == []


@pytest.mark.parametrize("name, metal, shape", [
    ("t_pd", "Pd", "T"), ("cis_pt", "Pt", "square_planar"), ("pd_pph3_4", "Pd", "tetrahedral"),
    ("ni_co_4", "Ni", "tetrahedral"), ("fe_co_5", "Fe", "trigonal_bipyramidal"), ("mo_co_6", "Mo", "octahedral"),
    ("cis_co", "Co", "octahedral"),
])
def test_slots_lengths_marks(example, name, metal, shape):
    length = 1.0 if shape in FLAT else STEREO
    want = sorted((round(a % 360, 2), length, mark) for a, mark in SLOTS[shape])
    got = _arms(example[name], metal)
    assert [(a, m) for a, _, m in got] == [(a, m) for a, _, m in want]
    for (a, n, _), (b, k, _) in zip(got, want):
        assert abs(a - b) < 0.01 and abs(n - k) < 0.001


@needs_refs
def test_slots_are_the_references():
    """Every shape's slots (direction and mark) and length class are coord_geom_x1.0's (style-spec.md §22)."""
    from chemdraw_refs.coord import coord_summary
    ref = coord_summary()
    by_shape = {"T-shaped": "T", "square planar": "square_planar", "tetrahedral": "tetrahedral",
                "trigonal bipyramidal": "trigonal_bipyramidal", "octahedral": "octahedral"}
    seen = set()
    for m in ref["metals"]:
        shape = by_shape.get(m["shape"])
        if shape is None or m["chelates"] and shape != "octahedral":
            continue
        seen.add(shape)
        got = sorted((round(g["angle"]) % 360, g["mark"] or None) for g in m["ligands"])
        assert got == sorted((round(a) % 360, k) for a, k in SLOTS[shape]), m["metal"]
        if not m["chelates"]:
            want = 1.0 if shape in FLAT else STEREO
            assert all(abs(g["length_per_bond"] - want) < 0.002 for g in m["ligands"])
    assert seen == set(by_shape.values())


@needs_refs
def test_hashes_start_at_the_metal_label(example):
    """A hash narrow at a metal label starts at the clip (style-spec.md §1.2): per metal, by first hash, the same
    hash counts as coord_geom_x1.0 and first hash centers within 0.1 pt (Pd(PPh3)4 drew one hash before). A count
    may differ by one where ChemDraw's D / HashSpacing lies within the label clip's error (§2.1, about 0.15 pt
    over both ends) of a count step: one Mo-CO hash (1.998, step 2.025; ours 2.054)."""
    hs = PRESET.lengths.hash_spacing
    ref = {}
    for e in mr.measure(mr.load("coord_geom_x1.0"))["stereo"]:
        if "Hash" in e["display"]:
            first = e["hashes"][0]["u"]
            d = (e["L"] - e["wide_end_gap"] - 0.6 - (first - 0.3)) / hs - 0.025
            step = abs(d - round(d)) < 0.15 / hs
            ref.setdefault(e["narrow_atom"], []).append((first, e["count"], step))
    ours = {}
    for name, m in example.items():
        if name in NOT_IN_REF:
            continue
        d = Drawer(m, PRESET)
        for b in m.bonds:
            if b.stereo == "hash":
                h = d.bond_geometry(b).hashes
                ours.setdefault(m.atoms[b.a].element, []).append((h[0][0], len(h)))
    assert ref.keys() == ours.keys()
    for metal in ref:
        assert len(ours[metal]) == len(ref[metal]), metal
        for (u, n), (r, rn, step) in zip(sorted(ours[metal]), sorted(ref[metal])):
            assert u == pytest.approx(r, abs=0.1), metal
            assert abs(n - rn) <= step, (metal, n, rn)


def test_cis_trans(example):
    """Square planar: ligands 1 and 3 trans."""
    for name, trans_cl in (("cis_pt", False), ("trans_pt", True)):
        m = example[name]
        pt = next(a for a in m.atoms if a.element == "Pt")
        cl = [a for a in m.atoms if a.element == "Cl"]
        angle = abs(math.degrees(math.atan2(cl[0].y - pt.y, cl[0].x - pt.x)
                                 - math.atan2(cl[1].y - pt.y, cl[1].x - pt.x))) % 360
        assert abs(min(angle, 360 - angle) - (180 if trans_cl else 90)) < 0.01


@pytest.mark.parametrize("name", ["ru_bpy3_delta", "ru_bpy3_lambda"])
def test_bpy_chelate(example, name):
    """Ru(bpy)3 as coord_geom_x1.0: the octahedral slots, Ru–N 2.0 bond lengths, each bpy over 60°."""
    got = _arms(example[name], "Ru")
    assert [(round(a), k) for a, _, k in got] == sorted((round(a) % 360, k) for a, k in SLOTS["octahedral"])
    assert all(abs(n - 2.0) < 0.01 for _, n, _ in got)


def test_delta_lambda_differ(example):
    """The two enantiomers pair different slots (coord_geom_x1.0's 566 and 858)."""
    def pairs(m):
        ru = next(a for a in m.atoms if a.element == "Ru")
        ns = [a for a in m.atoms if a.element == "N"]
        ang = {a.idx: round(math.degrees(math.atan2(-(a.y - ru.y), a.x - ru.x))) % 360 for a in ns}
        nb = {}
        for b in m.bonds:
            if ru.idx not in (b.a, b.b):
                nb.setdefault(b.a, set()).add(b.b)
                nb.setdefault(b.b, set()).add(b.a)
        out = set()
        for a in ns:  # N–C–C–N: the N three bonds away, not through Ru
            for b in ns:
                if a.idx < b.idx and any(c2 in nb[b.idx] for c1 in nb[a.idx] for c2 in nb[c1]):
                    out.add(tuple(sorted((ang[a.idx], ang[b.idx]))))
        return out
    assert pairs(example["ru_bpy3_delta"]) == {(30, 90), (150, 210), (270, 330)}
    assert pairs(example["ru_bpy3_lambda"]) == {(30, 330), (90, 150), (210, 270)}


def test_dppe_chelate(example):
    """A square-planar chelate as coord_geom_x1.0's (dppe)PdCl2 (turned -45°): the Cl 60° apart, the P 100°
    apart opposite them, Pd–P from the backbone (P...P 2.0 bond lengths, a hexagon's three edges). The Pd–Cl
    bonds are crowded (0.17 of the bond visible), so long bonds stretch every bond off Pd one step, the
    chelate ring scaled whole (stretch.py)."""
    got = _arms(example["dppe_pd"], "Pd")
    k = STEREO
    assert [a for a, _, _ in got] == [40.0, 140.0, 240.0, 300.0]
    assert all(abs(n - k) < 0.001 for a, n, _ in got if a in (240.0, 300.0))
    want = k / math.sin(math.radians(50.0))
    assert all(abs(n - want) < 0.01 for a, n, _ in got if a in (40.0, 140.0))


EN2 = "[Cl:2][Co+:1]12([Cl:3])(<-[NH2:4]CC[NH2:5]->1)<-[NH2:6]CC[NH2:7]->2"


@pytest.mark.parametrize("ligands, k", [([4, 7, 2, 3, 6, 5], 1.5),   # cis: en on a 60° and a 120° pair
                                        ([2, 3, 4, 5, 7, 6], 1.25)])  # trans: both on 120° pairs
def test_flexible_chelate_on_its_slots(ligands, k):
    """M5 r6: a flexible chelate (en) on a wedged shape: its N on their slots as far out as the Cl (every
    Co bond alike, whatever angle the pair spans on the page), its backbone an arc of bond-length bonds
    away from Co. cis steps to 1.5: at 1.25 two NH2 labels overlap (stretch.close_labels)."""
    (m,) = _mols(_species(smiles=EN2, coordination=[{"metal": 1, "shape": "octahedral", "ligands": ligands}])).values()
    got = _arms(m, "Co")
    assert [round(a) for a, _, _ in got] == sorted(round(a) % 360 for a, _ in SLOTS["octahedral"])
    assert all(abs(n - k) < 0.001 for _, n, _ in got)
    cs = [a for a in m.atoms if a.element == "C"]
    assert all(min(math.dist(c.p, m.atoms[w].p) for w, _ in m.neighbors(c.idx)) > 0.99 * L * k for c in cs)


def test_rigid_chelate_off_a_square_keeps_its_ring(example):
    """bpy stays rigid (Ru–N 2.0 over a 60° pair): only an acyclic backbone is fitted."""
    from chem_svg_cdxml.chem import parse_smiles
    from chem_svg_cdxml.coordination import _flexible
    bpy = parse_smiles("[Ru:1]1<-[n:2]2ccccc2-c2cccc[n:3]->12")
    idx = {a.GetAtomMapNum(): a.GetIdx() for a in bpy.GetAtoms()}
    assert _flexible(bpy, idx[1], idx[2], idx[3]) is None
    en = parse_smiles("[Co:1]1<-[NH2:2]CC[NH2:3]->1")
    idx = {a.GetAtomMapNum(): a.GetIdx() for a in en.GetAtoms()}
    assert len(_flexible(en, idx[1], idx[2], idx[3])) == 4


def test_rotate_and_flip():
    base = {"smiles": "[C:12](=O)=[Ni:11](=[C:13]=O)(=[C:14]=O)=[C:15]=O",
            "coordination": [{"metal": 11, "shape": "tetrahedral", "ligands": [12, 13, 14, 15]}]}
    turned = _arms(_mols(_species(**base, orientation={"rotate": 30}))["x"], "Ni")
    assert [(a, k) for a, _, k in turned] == sorted(((a + 30) % 360, k) for a, k in SLOTS["tetrahedral"])
    flipped = _arms(_mols(_species(**base, orientation={"flip_h": True}))["x"], "Ni")
    # mirrored, wedge and hash swapped: the same molecule
    swap = {"wedge": "hash", "hash": "wedge", None: None}
    assert [(a, k) for a, _, k in flipped] == sorted(((180 - a) % 360, swap[k]) for a, k in SLOTS["tetrahedral"])


def test_counterion_kept_apart():
    m = _mols(_species(smiles="[Cl:2][Pt:1]([Cl:3])(<-[NH3:4])<-[NH3:5].[K+].[Cl-]",
                       coordination=[{"metal": 1, "shape": "square_planar", "ligands": [2, 4, 3, 5]}]))["x"]
    pt = [a for a in m.atoms if a.element in ("Pt", "Cl", "N")][:5]
    k = next(a for a in m.atoms if a.element == "K")
    assert min(math.dist((k.x, k.y), (a.x, a.y)) for a in pt) > L


# --------------------------------------------------------------------------- refusals


@pytest.mark.parametrize("kw, msg", [
    ({"coordination": [{"metal": 1, "shape": "octahedral", "ligands": [2, 3]}]}, "6 ligands"),
    ({"coordination": [{"metal": 1, "shape": "square_planar", "ligands": [2, 2, 3, 4]}]}, "twice"),
    ({"coordination": [{"metal": 1, "shape": "square_pyramidal", "ligands": [2, 3, 4, 5, 6]}]}, "shape"),
    ({"coordination": [{"metal": 1, "shape": "linear", "ligands": [2, 3]}], "align_to": "y"}, "align_to"),
    ({"coordination": [{"metal": 1, "shape": "linear", "ligands": [2, 3]},
                       {"metal": 1, "shape": "linear", "ligands": [4, 5]}]}, "metal is given twice"),
])
def test_spec_refuses(kw, msg):
    with pytest.raises(ValueError, match=msg):
        Spec.model_validate({"preset": "acs1996", "species": {"x": {"smiles": "[Cl:2][Au:1][Cl:3]", **kw}}})


@pytest.mark.parametrize("smiles, group, msg", [
    ("[Cl:2][Au:1][Cl:3]", {"metal": 2, "shape": "linear", "ligands": [1, 3]}, "not a metal"),
    ("[Cl:2][Au:1][Cl:3].[Cl:4]", {"metal": 1, "shape": "linear", "ligands": [2, 4]}, "not bonded"),
    ("[Cl:2][Pd:1]([Cl:3])[Cl:4]", {"metal": 1, "shape": "linear", "ligands": [2, 3]}, "also bonded"),
    ("[Cl:2][Au:1][Cl:3]", {"metal": 1, "shape": "linear", "ligands": [2, 9]}, "no atom"),
    # en on trans slots
    ("[NH2:2]1CC[NH2:3]->[Pd:1]([Cl:4])([Cl:5])<-1", {"metal": 1, "shape": "square_planar", "ligands": [2, 4, 3, 5]},
     "trans"),
    # terpyridine: three donors on one ligand
    ("[Ru:1]23(<-[n:2]4ccccc4-c4cccc(-c5cccc[n:4]->35)[n:3]->24)([Cl:5])([Cl:6])[Cl:7]",
     {"metal": 1, "shape": "octahedral", "ligands": [2, 3, 4, 5, 6, 7]}, "tridentate"),
])
def test_layout_refuses(smiles, group, msg):
    with pytest.raises(ValueError, match=msg):
        _mols(_species(smiles=smiles, coordination=[group]))


# --------------------------------------------------------------------------- contexts (feature-matrix.md)

@pytest.mark.parametrize("kind", ["step", "mech", "cycle"])
def test_contexts(kind):
    """A coordination complex in a plain step, a curved-arrow step and a cycle: validates, draws and exports."""
    path = mr.REPO / f"tests/specs/coordination_{kind}_x1.0.yaml"
    assert validate(path) == []
    render_spec(path)
    _check_structure(spec_cdxml(path, warn=lambda m: None))


def test_not_a_resonance_contributor():
    sp = {"smiles": "[Cl:2][Au:1][Cl:3]", "coordination": [{"metal": 1, "shape": "linear", "ligands": [2, 3]}]}
    with pytest.raises(ValueError, match="resonance contributor"):
        Spec.model_validate({"preset": "acs1996", "species": {"a": sp, "b": sp}, "steps": [{"resonance": ["a", "b"]}]})


def test_left_co_stored_as_chemdraw_stores_it():
    """A left-hand CO (drawn OC, right-justified) is stored as "CO", as coord_geom_x1.0 stores it: ChemDraw reverses
    a right-justified CO on open, so a stored "OC" showed "CO" (phase 15 re-save). IPr, drawn unreversed, still
    stores PrI (phase 4c)."""
    from lxml import etree
    root = etree.fromstring(spec_cdxml(EXAMPLE, warn=lambda m: None).encode())
    right = ["".join(s.text or "" for s in t.iter("s")) for t in root.iter("t") if t.get("LabelJustification") == "Right"]
    assert right.count("CO") == 4 and "OC" not in right


# --------------------------------------------------------------------------- η groups on slots (C17)

ZEISE = "[CH2:1]=[CH2:2].[Cl:22][Pt-:21]([Cl:23])[Cl:24]"


def _eta(m, metal_symbol):
    """(direction degrees ccw on screen, distance / bond length) of the metal's η group: the C=C's midpoint or
    the η³ chain's central atom; and the η² C=C's direction."""
    metal = next(a for a in m.atoms if a.element == metal_symbol)
    (g,) = m.haptic
    ats = [m.atoms[i] for i in g.atoms]
    if g.kind == "eta2":
        cx, cy = (ats[0].x + ats[1].x) / 2, (ats[0].y + ats[1].y) / 2
    else:
        cx, cy = ats[1].x, ats[1].y
    dx, dy = cx - metal.x, -(cy - metal.y)
    along = math.degrees(math.atan2(-(ats[-1].y - ats[0].y), ats[-1].x - ats[0].x)) % 180
    return round(math.degrees(math.atan2(dy, dx)) % 360, 2), round(math.hypot(dx, dy) / L, 3), round(along, 2)


def test_eta2_on_a_square_planar_slot():
    """Zeise's anion: the C=C on the right slot, its midpoint eta2_distance out, square to the slot; the Cl on the
    other three slots, a bond length each."""
    m = _mols(_species(smiles=ZEISE, haptic=[{"metal": 21, "atoms": [1, 2]}],
                       coordination=[{"metal": 21, "shape": "square_planar", "ligands": [22, 23, 1, 24]}]))["x"]
    assert _eta(m, "Pt") == (0.0, PRESET.haptic.eta2_distance, 90.0)
    assert [(a, k) for a, k, _ in _arms(m, "Pt")] == [(90.0, 1.0), (180.0, 1.0), (270.0, 1.0)]


def test_eta2_substituent_away_from_the_metal():
    m = _mols(_species(smiles="[CH2:1]=[CH:2]C.[Cl:22][Pt-:21]([Cl:23])[Cl:24]",
                       haptic=[{"metal": 21, "atoms": [1, 2]}],
                       coordination=[{"metal": 21, "shape": "square_planar", "ligands": [22, 1, 24, 23]}]))["x"]
    assert _eta(m, "Pt")[:2] == (90.0, PRESET.haptic.eta2_distance)
    pt = next(a for a in m.atoms if a.element == "Pt")
    me = next(a for a in m.atoms if a.element == "C" and not a.haptic)
    assert pt.y - me.y > PRESET.haptic.eta2_distance * L  # the methyl beyond the C=C, away from Pt


def test_eta3_on_a_slot():
    """An η³ allyl on T's up slot: the central atom (1 + arc_apex) bond lengths out (haptic's η³ placement), the η line
    (metal to the arc's apex) stretched with the Cl–Pd–Cl bonds (stretch.py)."""
    m = _mols(_species(smiles="[CH2:1]=[CH:2][CH2:3].[Cl:22][Pd:21][Cl:23]",
                       haptic=[{"metal": 21, "atoms": [1, 2, 3]}],
                       coordination=[{"metal": 21, "shape": "T", "ligands": [22, 23, 3]}]))["x"]
    ang, dist, _ = _eta(m, "Pd")
    arms = _arms(m, "Pd")
    assert [a for a, _, _ in arms] == [0.0, 180.0] and arms[0][1] == arms[1][1]  # Cl–Pd–Cl: long bonds, alike
    k = arms[0][1]
    assert k == STEREO  # crowded at 1.0: stretched one step
    assert (ang, dist) == (90.0, round(k + PRESET.haptic.arc_apex, 3))


@pytest.mark.parametrize("flip", [False, True])
def test_eta2_on_a_wedge_slot_is_plain(flip):
    """(η²-C2H4)Fe(CO)4 with the C=C on the trigonal bipyramid's front (wedge) slot: no wedge drawn, the hash kept
    (swapped by a flip, as every coordination mark)."""
    sp = Spec.model_validate({"preset": "acs1996", "labels": {31: "CO", 32: "CO", 33: "CO", 34: "CO"}, "species": {"x": {
        "smiles": "[CH2:1]=[CH2:2].[*:31][Fe:21]([*:32])([*:33])[*:34]",
        "haptic": [{"metal": 21, "atoms": [1, 2]}], "orientation": {"flip_h": flip},
        "coordination": [{"metal": 21, "shape": "trigonal_bipyramidal", "ligands": [31, 32, 33, 1, 34]}]}}})
    m = _mols(sp)["x"]
    marks = [k for _, _, k in _arms(m, "Fe") if k]
    assert marks == (["wedge"] if flip else ["hash"])
    ang, dist, _ = _eta(m, "Fe")
    assert ang == (210.0 if flip else 330.0)
    (k,) = {k for _, k, _ in _arms(m, "Fe")}  # the CO bonds alike; the η line as long relative to haptic's
    assert dist == pytest.approx(k * PRESET.haptic.eta2_distance, abs=1e-3)


def test_eta_line_stretched_with_the_bonds():
    """(η²-C2H4)Fe(CO)4 with the C=C equatorial left (the example's): the CO bonds crowded, stretched one step, and
    the η line with them (stretch.py); long_bonds: off leaves both at their own lengths."""
    for mode, k in (("auto", STEREO), ("off", 1.0)):
        sp = Spec.model_validate({"preset": "acs1996", "labels": {31: "CO", 32: "CO", 33: "CO", 34: "CO"}, "species": {
            "x": {"smiles": "[CH2:1]=[CH2:2].[*:31][Fe:21]([*:32])([*:33])[*:34]", "long_bonds": mode,
                  "haptic": [{"metal": 21, "atoms": [1, 2]}],
                  "coordination": [{"metal": 21, "shape": "trigonal_bipyramidal", "ligands": [31, 32, 1, 33, 34]}]}}})
        m = _mols(sp)["x"]
        assert {a for _, a, _ in _arms(m, "Fe")} == {k}, mode
        assert _eta(m, "Fe")[:2] == (180.0, round(k * PRESET.haptic.eta2_distance, 3)), mode


def test_eta_complex_with_a_counterion_stays_whole():
    """The η ligand is its own SMILES fragment: it stays with its metal when a counterion is moved clear."""
    m = _mols(_species(smiles=ZEISE + ".[K+]", haptic=[{"metal": 21, "atoms": [1, 2]}],
                       coordination=[{"metal": 21, "shape": "square_planar", "ligands": [22, 23, 1, 24]}]))["x"]
    assert _eta(m, "Pt")[:2] == (0.0, PRESET.haptic.eta2_distance)


@pytest.mark.parametrize("kw, msg", [
    ({"haptic": [{"metal": 21, "atoms": [1, 2]}],
      "coordination": [{"metal": 21, "shape": "T", "ligands": [22, 23, 24]}]}, r"one of its atoms \[1, 2\] \(none"),
    ({"haptic": [{"metal": 21, "atoms": [1, 2]}],
      "coordination": [{"metal": 21, "shape": "square_planar", "ligands": [22, 1, 2, 24]}]}, "more than one"),
    ({"haptic": [{"metal": 21, "ring": 1}],
      "coordination": [{"metal": 21, "shape": "square_planar", "ligands": [22, 23, 1, 24]}]}, "ring can't take"),
    ({"haptic": [{"metal": 25, "atoms": [1, 2]}],
      "coordination": [{"metal": 21, "shape": "T", "ligands": [22, 23, 24]}]}, "no coordination entry"),
])
def test_eta_spec_refuses(kw, msg):
    with pytest.raises(ValueError, match=msg):
        Spec.model_validate({"preset": "acs1996", "species": {"x": {"smiles": ZEISE, **kw}}})


def test_wedge_to_a_nitrile_carbon_ends_flat():
    """A wedge from a metal to an unlabeled C≡N carbon (ferricyanide) ends flat at the carbon: the triple bond
    runs straight on, so it gives the V notch no corner. Its edge used to cut the side back near the metal, giving
    a polygon folded over the Fe label (M5 r7)."""
    spec = _species(smiles="N#[C:2][Fe-3:1]([C:3]#N)([C:4]#N)([C:5]#N)([C:6]#N)[C:7]#N",
                    coordination=[{"metal": 1, "shape": "octahedral", "ligands": [2, 3, 4, 5, 6, 7]}])
    (m,) = molecules(spec, mr.REPO)
    d = Drawer(m, PRESET)
    wedges = [b for b in m.bonds if b.stereo == "wedge"]
    assert len(wedges) == 2
    for b in wedges:
        fr = d.frame(b)
        poly = d.bond_geometry(b).polygon
        assert len(poly) == 4
        u = [(p[0] - fr.o[0]) * fr.u[0] + (p[1] - fr.o[1]) * fr.u[1] for p in poly]
        assert u[1] == pytest.approx(fr.L) and u[2] == pytest.approx(fr.L)  # the flat end on the carbon
        assert u[0] < u[1] and u[3] < u[2]  # the sides run out from the metal
