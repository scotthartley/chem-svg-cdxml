"""Polymers (style-spec.md §17; polymer.py, polymer_layout.py, polymer_marks.py): assembly, the backbone layout, stretched crossing bonds,
brackets, subscripts, the random copolymer's slash and ratio, block junctions, wavy chain ends,
per-bond lengths and reactant coefficients. Against ChemDraw: test_polymer_vs_chemdraw.py."""

import math
from pathlib import Path

import pytest
import yaml
from layouts import example

from chem_svg_cdxml import decorations, polymer, polymer_layout, polymer_marks
from chem_svg_cdxml.figure import build_figure
from chem_svg_cdxml.layout import build_scheme
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import Polymer, Spec
from chem_svg_cdxml.species import molecules

P = load_preset("acs1996")
L = P.lengths.bond_length


def _spec(species: dict, **extra) -> Spec:
    return Spec.model_validate({"species": species, **extra})


@pytest.fixture(scope="module")
def mols():
    spec = Spec.model_validate(yaml.safe_load(example("m7_polymers_x1.0").read_text()))
    return {m.name: m for m in molecules(spec, Path("."))}


def _crossings(m):
    """(length / L, angle deg (y up) from the inner atom) of each crossing bond, left to right."""
    out = []
    for pr in m.polymer.pairs:
        for bi, inner in pr.crossing:
            b = m.bonds[bi]
            o = b.b if b.a == inner else b.a
            d = (m.atoms[o].x - m.atoms[inner].x, m.atoms[o].y - m.atoms[inner].y)
            out.append((math.hypot(*d) / L, math.degrees(math.atan2(-d[1], d[0]))))
    return out


def test_assemble_joins_head_to_tail_with_bare_ends():
    mol = polymer.assemble(Polymer(units=["*CC(*)c1ccccc1"]))
    ends = [a for a in mol.GetAtoms() if a.HasProp(polymer.POLY_END)]
    assert [a.GetAtomicNum() for a in ends] == [0, 0]
    assert sorted(a.GetIntProp(polymer.POLY_SEG) for a in ends) == [0, 2]
    assert sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms()) == 8


def test_assemble_end_groups_replace_the_bare_ends():
    mol = polymer.assemble(Polymer(start="N#CC(C)(C)*", units=["*CC(*)c1ccccc1"], end="Br*"))
    assert not any(a.GetAtomicNum() == 0 for a in mol.GetAtoms())
    assert {a.GetSymbol() for a in mol.GetAtoms() if a.GetIntProp(polymer.POLY_SEG) == 2} == {"Br"}


@pytest.mark.parametrize("p, msg", [
    (dict(units=["*CCc1ccccc1"]), "needs two '*'"),
    (dict(units=["*CC(*)C"], start="CC"), "needs one '*'"),
    (dict(units=["*[CH2:1]C(*)C"], end="[CH3:1]*"), "unique across"),
])
def test_assemble_errors(p, msg):
    with pytest.raises(ValueError, match=msg):
        polymer.assemble(Polymer(**p))


def test_backbone_horizontal_pendants_below(mols):
    m = mols["ps_x"]
    ring = [a for a in m.atoms if a.seg == 1 and any(a.idx in r for r in m.rings)]
    backbone = [a for a in m.atoms if a.seg == 1 and not any(a.idx in r for r in m.rings)]
    assert min(a.y for a in ring) > max(a.y for a in backbone)  # y down: the phenyl hangs below


@pytest.mark.parametrize("name", ["ps_x", "ps_ends"])
def test_crossing_bonds_kept_or_stretched_as_polymer_x1_0(mols, name):
    """PS: the left crossing bond stays 1 x at the zigzag's 150 deg, the bracket at its midpoint; the
    right one passes the phenyl, so it is 2 x with its rise kept (polymer_x1.0: 28.8 pt at 15 deg).
    With end groups too (NC-CMe2 ... Br, inbox r3 2026-11-25): the CH-Br bond is the shallow one, as
    in the reference (lessons.md 2026-11-30)."""
    (l_len, l_ang), (r_len, r_ang) = _crossings(mols[name])
    assert l_len == pytest.approx(1.0, abs=1e-3) and l_ang == pytest.approx(-150.0, abs=0.5) or \
        l_ang == pytest.approx(150.0, abs=0.5)
    assert r_len == pytest.approx(P.polymer.crossing_stretch, abs=1e-3)
    assert abs(r_ang) == pytest.approx(math.degrees(math.asin(0.25)), abs=0.5)  # rise L/2 over 2L: 14.5 deg
    m = mols[name]
    pr = m.polymer.pairs[0]
    bi, inner = pr.crossing[0]
    b = m.bonds[bi]
    mid = (m.atoms[b.a].x + m.atoms[b.b].x) / 2
    assert pr.x[0] == pytest.approx(mid, abs=1e-6)


def test_ring_backbone_unstretched(mols):
    assert [round(x, 3) for x, _ in _crossings(mols["ppp"])] == [1.0, 1.0]


def test_brackets_share_height_and_lip(mols):
    for name in ("ps_ends", "pmma", "random", "block"):
        m = mols[name]
        tops = {round(p.top, 6) for p in m.polymer.pairs}
        bottoms = {round(p.bottom, 6) for p in m.polymer.pairs}
        assert len(tops) == len(bottoms) == 1
        enclosed = [m.atoms[i] for p in m.polymer.pairs for i in p.atoms]
        assert m.polymer.pairs[0].top < min(a.y for a in enclosed)
        assert m.polymer.pairs[0].bottom > max(a.y for a in enclosed)


def test_subscript_at_the_right_bracket(mols):
    pr = mols["ps_n1"].polymer.pairs[0]
    assert pr.label_origin == pytest.approx((pr.x[1] + P.polymer.label_dx, pr.bottom + P.polymer.label_drop))
    runs = decorations.subscript_runs("n-1")
    assert [(r.text, r.style) for r in runs] == [("n", "italic"), ("−1", "regular")]
    assert [(r.text, r.style) for r in decorations.subscript_runs("10")] == [("10", "regular")]


def test_random_slash_and_ratio(mols):
    m = mols["random"]
    (bi, a, b), = m.polymer.slashes
    bond = m.bonds[bi]
    p, q = m.atoms[bond.a].p, m.atoms[bond.b].p
    assert math.dist(p, q) == pytest.approx(P.polymer.crossing_stretch * L, abs=0.05)
    assert ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2) == pytest.approx(((p[0] + q[0]) / 2, (p[1] + q[1]) / 2))
    assert math.dist(a, b) == pytest.approx(P.polymer.slash_length)
    left, right = sorted((p, q))
    turn = math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]) - math.atan2(right[1] - left[1], right[0] - left[0])) % 180
    assert turn == pytest.approx(P.polymer.slash_angle, abs=1e-6)
    assert len(m.polymer.pairs) == 1
    ink = decorations.ratio_line(m.polymer, P).ink()
    assert (ink[0] + ink[2]) / 2 == pytest.approx(sum(m.polymer.pairs[0].x) / 2, abs=1e-6)


def test_block_brackets_apart_on_the_junction(mols):
    m = mols["block"]
    a, b = m.polymer.pairs
    assert [p.label for p in (a, b)] == ["m", "n"]
    assert b.x[0] - a.x[1] >= P.polymer.block_gap - 1e-6
    assert a.crossing[1][0] == b.crossing[0][0]  # one bond crosses both brackets


def test_marks_drawn_in_the_species_group():
    fig = build_figure(example("m7_polymers_x1.0"))
    ids = [g.id for sp in fig.root.children for g in sp.children]
    assert "species-random-polymer" in ids
    poly = next(g for sp in fig.root.children for g in sp.children if g.id == "species-random-polymer")
    srcs = {leaf.source for leaf in poly.leaves()}
    assert any(s.startswith("polymer-slash:") for s in srcs) and "polymer-ratio" in srcs


def test_wavy_chain_end():
    spec = Spec.model_validate(yaml.safe_load(example("m7_chain_end_x1.0").read_text()))
    m, = molecules(spec, Path("."))
    end = next(a for a in m.atoms if a.end == "wavy")
    assert end.element == "C" and not end.num_h
    path, = decorations.wavy_ends(m, P)
    box = path.ink_bbox()
    nb = m.atoms[m.neighbors(end.idx)[0][0]]
    bond = (end.x - nb.x, end.y - nb.y)  # the squiggle runs across the bond, centered on its end
    chord = (path.segments[-1][-1][0] - path.segments[0][1][0], path.segments[-1][-1][1] - path.segments[0][1][1])
    assert abs(bond[0] * chord[0] + bond[1] * chord[1]) / math.hypot(*bond) / math.hypot(*chord) < 0.05  # ends on a crest, as ChemDraw's
    span = math.hypot(box[2] - box[0], box[3] - box[1])
    assert span == pytest.approx(math.hypot(P.polymer.wave_length, 2 * P.polymer.wave_amplitude), abs=1.5)
    assert ((box[0] + box[2]) / 2, (box[1] + box[3]) / 2) == pytest.approx(end.p, abs=0.6)


def test_bond_lengths_override():
    spec = _spec({"x": {"smiles": "[CH3:1][CH2:2][CH2:3]c1ccccc1", "bond_lengths": {"2-3": 2.0}}})
    m, = molecules(spec, Path("."))
    by = {a.map: a for a in m.atoms if a.map}
    assert math.dist(by[2].p, by[3].p) == pytest.approx(2 * L, abs=1e-6)
    assert math.dist(by[1].p, by[2].p) == pytest.approx(L, abs=0.01)


def test_bond_lengths_ring_bond_refused():
    spec = _spec({"x": {"smiles": "[CH2:1]1[CH2:2]CCCC1", "bond_lengths": {"1-2": 2.0}}})
    with pytest.raises(ValueError, match="acyclic"):
        molecules(spec, Path("."))


def test_coefficient_before_its_reactant():
    lay = build_scheme(Spec.model_validate(yaml.safe_load(example("m7_scheme_x1.0").read_text())), Path("."))
    ln, = lay.coefficients
    ink = ln.ink()
    sty = lay.species["styrene"].group.ink_bbox()
    assert sty[0] - ink[2] == pytest.approx(P.polymer.coefficient_gap)
    assert (ink[1] + ink[3]) / 2 == pytest.approx(lay.steps[0].tail[1], abs=1e-6)  # centered on the arrow axis
    assert [r.style for r in ln.runs] == ["italic"]  # like the subscript (user choice 2026-11-25; polymer_x1.0 has it roman)


@pytest.mark.parametrize("p, msg", [
    (dict(units=["*CC(*)C", "*CC(*)C"]), "kind homo takes one unit"),
    (dict(kind="random", units=["*CC(*)C"]), "two or more units"),
    (dict(units=["*CC(*)C"], ratio="1:1"), "random copolymer only"),
    (dict(kind="block", units=["*CC(*)C", "*CC(*)C"], label="n"), "go on its units"),
    (dict(kind="random", units=["*CC(*)C", {"smiles": "*CC(*)C", "bracket": False}, "*CC(*)C"]), "bracket: false"),
    (dict(units=[{"smiles": "*CC(*)C", "bracket": False}]), "bracket: false"),
    (dict(kind="block", units=[{"smiles": "*CC(*)C", "bracket": False}, "*CC(*)C", "*CC(*)C"]), "polymer.start"),
    (dict(kind="block", units=["*CC(*)C", "*CC(*)C", {"smiles": "*CC(*)C", "bracket": False}]), "polymer.end"),
    (dict(kind="block", units=["*CC(*)C", {"smiles": "*CSC*", "bracket": False, "label": "x"}, "*CC(*)C"]),
     "drop its label"),
    (dict(kind="block", units=["*CC(*)C", {"smiles": "*CSC*", "bracket": False}]), "polymer.end"),
])
def test_polymer_schema(p, msg):
    with pytest.raises(ValueError, match=msg):
        Polymer(**p)


def _angles(m, i):
    """Bond directions (deg, y up, 0-360) round atom i."""
    a = m.atoms[i]
    return sorted(math.degrees(math.atan2(-(m.atoms[j].y - a.y), m.atoms[j].x - a.x)) % 360 for j, _ in m.neighbors(i))


def _on_grid(m, ids):
    """Every bond round the atoms `ids` on the 30 deg grid, and no two bonds at one atom under 60 deg."""
    for i in ids:
        ang = _angles(m, i)
        assert all(min(x % 30, 30 - x % 30) < 0.5 for x in ang), (m.atoms[i].element, ang)
        gaps = [(b - a) for a, b in zip(ang, ang[1:] + [ang[0] + 360])]
        assert min(gaps) > 59.5, (m.atoms[i].element, ang)


def test_ester_pendants_at_120(mols):
    """PMMA's ester as polymer_x1.0 draws it: C=O down-left, O down-right, its methyl straight down,
    every unstretched bond on the 30 deg grid; the quaternary carbon's methyl up, between the
    backbone bonds at 60 deg."""
    for name in ("pmma", "random", "block"):
        m = mols[name]
        stretched = {bi for pr in m.polymer.pairs for bi, _ in pr.crossing} | {bi for bi, *_ in m.polymer.slashes}
        ids = [a.idx for a in m.atoms if a.end is None and not any(b.idx in stretched for b in m.bonds
                                                                   if a.idx in (b.a, b.b))]
        _on_grid(m, ids)
    m = mols["pmma"]
    o2 = next(a for a in m.atoms if a.element == "O" and any(b.order == 2 for b in m.bonds if a.idx in (b.a, b.b)))
    c = m.atoms[m.neighbors(o2.idx)[0][0]]
    assert sorted(_angles(m, c.idx)) == pytest.approx([90, 210, 330], abs=0.5)


def test_start_group_continues_the_zigzag(mols):
    """AIBN's quaternary carbon: the nitrile continues the backbone zigzag (straight through its
    sp carbon), one methyl between the backbone bonds at 60 deg, the other 120 deg from both."""
    m = mols["ps_ends"]
    cq = next(a for a in m.atoms if a.seg == 0 and len(m.neighbors(a.idx)) == 4)
    ang = _angles(m, cq.idx)
    assert ang == pytest.approx([30, 90, 150, 270], abs=0.5)
    cn = next(a for a in m.atoms if a.seg == 0 and any(b.order == 3 for b in m.bonds if a.idx in (b.a, b.b))
              and a.element == "C")
    assert _angles(m, cn.idx) == pytest.approx([150, 330], abs=0.5)


def test_chain_end_drawn_as_a_growing_chain():
    """polymer_x1.0's ~~CH2-CH(Ph)•: the chain end on the left, the CH2 up, Ph straight down."""
    spec = Spec.model_validate(yaml.safe_load(example("m7_chain_end_x1.0").read_text()))
    m, = molecules(spec, Path("."))
    end = next(a for a in m.atoms if a.end == "wavy")
    ch2 = m.atoms[m.neighbors(end.idx)[0][0]]
    ch = next(m.atoms[j] for j, _ in m.neighbors(ch2.idx) if j != end.idx)
    ph = next(m.atoms[j] for j, _ in m.neighbors(ch.idx) if j != ch2.idx)
    assert end.x < ch2.x < ch.x and ch2.y < end.y
    assert ph.x == pytest.approx(ch.x, abs=1e-6) and ph.y > ch.y


def test_chain_end_pendants_kept_apart_by_a_stretched_bond():
    """~~CH2CH(Ph)CH2CH(Ph)•: both Ph straight down, the bond leaving the first CH(Ph) CHAIN_STRETCH x
    long (rise kept) so the rings don't meet."""
    spec = _spec({"x": {"smiles": "[*:1][CH2:2][CH:3](c1ccccc1)[CH2:4][CH:5]c1ccccc1", "chain_ends": [1]}})
    m, = molecules(spec, Path("."))
    by = {a.map: a for a in m.atoms if a.map}
    for k in (3, 5):
        ph = next(m.atoms[j] for j, _ in m.neighbors(by[k].idx) if m.atoms[j].map is None or m.atoms[j].map == 0)
        assert ph.x == pytest.approx(by[k].x, abs=1e-6) and ph.y > by[k].y
    assert math.dist(by[3].p, by[4].p) == pytest.approx(polymer_layout.CHAIN_STRETCH * L, abs=0.01)
    assert math.dist(by[4].p, by[5].p) == pytest.approx(L, abs=0.01)


def test_chain_stretch_is_the_presets():
    for name in ("acs1996", "acs1996_x0.8", "acs1996_x0.6", "presentation_x1.0"):
        assert load_preset(name).polymer.crossing_stretch == polymer_layout.CHAIN_STRETCH


@pytest.fixture(scope="module")
def raft():
    spec = Spec.model_validate(yaml.safe_load(example("m7_raft_x1.0").read_text()))
    return {m.name: m for m in molecules(spec, Path("."))}


@pytest.mark.parametrize("name, units, stretch", [
    ("adduct", None, None),  # PMMA's ester reaches past the midpoint: stretched as homopolymer PMMA's right bond
    ("pe", ["*CC*", {"smiles": "*CSC*", "bracket": False}, "*CC*"], 1.0),
])
def test_bracketless_segment_between_blocks(raft, mols, name, units, stretch):
    """bracket: false: the linker (the RAFT adduct's S-C(Z)-S) has no brackets; the blocks keep
    theirs with the start / end side's rule on the junction bonds to it (the bracket at the bond's
    midpoint if that clears min_gap_x, else the bond stretched), the linker's ink at least
    min_gap_x from each bracket."""
    if units:
        spec = _spec({name: {"polymer": {"kind": "block", "units": units}}})
        m = next(x for x in molecules(spec, Path(".")) if x.name == name)
    else:
        m = raft[name]
    pairs = m.polymer.pairs
    assert [pr.label for pr in pairs] == ["m", "n"]
    linker = {a.idx for a in m.atoms if a.seg == 2}
    assert not any(linker & set(pr.atoms) for pr in pairs)
    if stretch is None:
        stretch = _crossings(mols["pmma"])[1][0]
        assert stretch > P.polymer.crossing_stretch - 1e-6
    assert [ln for ln, _ in _crossings(m)][1:3] == pytest.approx([stretch, stretch], abs=1e-3)
    ink = polymer_marks._ink(m, P, linker)
    assert ink[0] - pairs[0].x[1] >= P.polymer.min_gap_x - 1e-6
    assert pairs[1].x[0] - ink[2] >= P.polymer.min_gap_x - 1e-6


def test_bracketless_unit_has_no_label():
    p = Polymer(kind="block", units=["*CC(*)C", {"smiles": "*CSC*", "bracket": False}, "*CC(*)C"])
    assert p.labels() == ["m", "n"]


def test_long_end_group_continues_the_backbone(raft):
    """An end group's longest chain (C-C(q)-S-C-S-C(q)-C(=O)-O) stays on the backbone's zigzag:
    its atoms on the zigzag's two levels, the S-C-S-C chain on the 30 deg grid."""
    m = raft["long_end"]
    by_map = {a.map: a for a in m.atoms if a.map}
    levels = [m.atoms[inner].y for _, inner in m.polymer.pairs[0].crossing]  # CH2 and C(q): one per level
    assert abs(levels[0] - levels[1]) > 1.0
    chain = [by_map[k] for k in (22, 23, 24, 26, 27)]
    for a in chain:
        assert min(abs(a.y - y) for y in levels) < 1e-3, (a.id, a.y, levels)
    _on_grid(m, [by_map[k].idx for k in (23, 24, 26)])


@pytest.mark.parametrize("name", ["pmma", "random", "block", "ps_x"])
def test_bracket_beside_a_stretched_bond_matches_its_pair(mols, name):
    """User review 2026-11-25: a bracket beside a stretched crossing bond sits as far from the ink as
    the pair's other bracket at its midpoint (PMMA 2.74 / 2.74, not 2.74 / gap_x), within
    [min_gap_x, gap_x]."""
    m = mols[name]
    for pr in m.polymer.pairs:
        box = polymer_marks._ink(m, P, set(pr.atoms))
        left, right = box[0] - pr.x[0], pr.x[1] - box[2]
        assert left == pytest.approx(right, abs=0.1)
        assert P.polymer.min_gap_x <= left <= P.polymer.gap_x


def test_dithioester_end_group_continues_into_its_ring():
    """A RAFT end group S-C(=S)-Ph: the phenyl continues the backbone zigzag and the thione S is the
    pendant (as the backbone ended at the S, the phenyl hung below and met the ester's O, and the tree
    layout fell back to the depictor's)."""
    p = Polymer(start="N#CC(C)(C)*", units=["*CC(*)(C)C(=O)OC"], end="*SC(=S)c1ccccc1")
    mol = polymer.assemble(p)
    path = polymer_layout._backbone(mol)
    assert [mol.GetAtomWithIdx(i).GetSymbol() for i in path] == ["C", "C", "C", "S", "C"]
    m, = molecules(_spec({"pmma": {"polymer": p.model_dump(exclude_defaults=True)}}), Path("."))
    cs = next(a for a in m.atoms if a.seg == 2 and a.element == "C" and len(m.neighbors(a.idx)) == 3
              and any(m.atoms[j].element == "S" for j, _ in m.neighbors(a.idx)))
    assert _angles(m, cs.idx) == pytest.approx([30, 150, 270], abs=0.5)  # S in, ring on, =S down
    crossing = {i for pr in m.polymer.pairs for bi, _ in pr.crossing for i in (m.bonds[bi].a, m.bonds[bi].b)}
    _on_grid(m, [a.idx for a in m.atoms if a.seg in (0, 2) and a.idx not in crossing])


def test_bond_lengths_on_a_junction_keep_its_rise():
    """issues 2026-12-05: bond_lengths on a random copolymer's slashed bond made it longer along its own
    direction and finish() then re-stretched it to crossing_stretch keeping that larger rise: unit 2 rose.
    A bond between segments now takes the given length level, in place of crossing_stretch."""
    def junction(bond_lengths):
        spec = _spec({"x": {"polymer": {"kind": "random", "start": "OC(=O)C(C)*",
                                        "units": ["*C[CH:1](*)C(O)=O", "*[CH2:2]C(*)C(N)=O"], "end": "*SC(=S)SCC",
                                        "ratio": "30:70", "label": 100}, "bond_lengths": bond_lengths}})
        m, = molecules(spec, Path("."))
        by = {a.map: a for a in m.atoms if a.map}
        return math.dist(by[1].p, by[2].p) / L, by[2].y - by[1].y

    length0, rise0 = junction({})
    length, rise = junction({"1-2": 2.6})
    assert length0 == pytest.approx(P.polymer.crossing_stretch)
    assert length == pytest.approx(2.6)
    assert rise == pytest.approx(rise0)


def test_random_copolymer_mirrors_pendants_whose_labels_meet():
    """issues 2026-12-07: poly(acrylamide-co-acrylic acid) drew the amide's NH2 on the acid's HO across the
    slashed bond. finish() mirrors the units' upright side groups: each C=O points at the other unit, the
    same drawing as the workaround (branches reordered in the SMILES), and validate passes."""
    from chem_svg_cdxml.draw_mol import Drawer
    from chem_svg_cdxml.label_checks import check_labels

    def draw(units):
        spec = _spec({"x": {"polymer": {"kind": "random", "units": units, "start": "OC(=O)C(C)*",
                                        "end": "*SC(=S)SCC", "label": 100, "ratio": "70:30"}}})
        m, = molecules(spec, Path("."))
        return m

    m = draw(["*CC(*)C(N)=O", "*CC(*)C(=O)O"])
    hand = draw(["*CC(*)C(=O)N", "*CC(*)C(O)=O"])

    def heteroatoms(mol, s):
        return sorted((a.element, a.num_h, round(a.x, 2), round(a.y, 2)) for a in mol.atoms
                      if a.seg == s and a.element in ("N", "O"))
    for s in (1, 2):
        assert heteroatoms(m, s) == heteroatoms(hand, s)
    n, = (a for a in m.atoms if a.element == "N")
    oh, = (a for a in m.atoms if a.seg == 2 and a.element == "O" and a.num_h)
    c = [a for a in m.atoms if a.seg in (1, 2) and a.element == "C" and any(o.element == "O" for o in
         (m.atoms[j] for j, _ in m.neighbors(a.idx)))]
    assert n.x < c[0].x and oh.x > c[1].x  # the wide labels point outward
    d = Drawer(m, P)
    assert not [p for p in check_labels("x", d.draw("x"), m, d) if "label overlaps" in p]


def test_random_copolymer_without_clash_is_not_mirrored(mols):
    """Units whose labels clear each other keep the layout's pendants (polymer_x1.0's random PMMA/PEMA)."""
    m = mols["random"]
    for a in m.atoms:
        if a.seg in (1, 2) and a.element == "O" and any(m.bonds[b.idx].order == 2 for _, b in m.neighbors(a.idx)):
            c = m.atoms[m.neighbors(a.idx)[0][0]]
            assert a.x < c.x  # =O toward the head, as the reference's esters
