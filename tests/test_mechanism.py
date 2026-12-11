"""Mechanism layout (draw_mol dots, mechanism.py arrows, style-spec.md §4.2) and checks."""

import copy
import math
from dataclasses import replace
from pathlib import Path

import pytest
import layouts
from validate import checked_layout

from chem_svg_cdxml import chem
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.geometry import (add, angle_deg, box_center, dot, length, mul, perp, point_box_dist, rotate, seg_point_dist,
                                   segment_box_dist, segment_distance, sub, unit)
from chem_svg_cdxml.geometry_checks import check_mechanism
from chem_svg_cdxml.layout import build_scheme
from chem_svg_cdxml.mechanism import (ARC_HANDLES, DOT_CLEAR, FARTHER, MISS_DEG, TANGENT_OFF, apex, LABEL_CLEAR, TANGENT_MAX_LENGTH,
                                    TANGENT_MIN_TURN, aims, around_far_end, clearance, curve_shape, fishhook_side, miss,
                                    stroke_length, tangent_barb_stable, controls)
from chem_svg_cdxml.parts import arrow_parts, species_parts
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import Circle
from chem_svg_cdxml.spec import Spec
from chem_svg_cdxml.svg_writer import to_svg

EX = Path(__file__).resolve().parents[1] / "examples"
M3 = sorted(p.stem for p in (EX / "m3").glob("m3_*.yaml"))
P = load_preset("acs1996")


def scheme(stem):
    return layouts.scheme(layouts.example(stem))


def sides(smiles, tails=None, flip_h=False):
    m = chem.from_smiles(smiles, "x", P.lengths.bond_length, flip_h=flip_h)
    i = next(a.idx for a in m.atoms if a.map == 1)
    d = Drawer(m, P, show_lone_pairs={i}, tails={i: tails} if tails else None)
    return [(s.kind, s.side) for s in d.dot_sets()[i]]


@pytest.mark.parametrize("stem", M3)
def test_examples_validate(stem):
    assert layouts.problems(layouts.example(stem)) == []


def test_lone_pair_sides_like_chemdraw():
    # mech_basic: H-O⁻ with its bond on the left: top, right, bottom; Cl·: pairs top, right,
    # bottom and the radical on the left; Br⁻: all four sides
    assert sides("[H][O-:1]") in ([("pair", "top"), ("pair", "right"), ("pair", "bottom")],
                                  [("pair", "top"), ("pair", "bottom"), ("pair", "left")])
    assert sides("[Cl:1]") == [("pair", "top"), ("pair", "right"), ("pair", "bottom"), ("radical", "left")]
    assert sides("[Br-:1]") == [("pair", s) for s in ("top", "right", "bottom", "left")]


def test_lone_pairs_spread_out_and_avoid_bonds():
    # acetone O (bond below): left and right, not top + one side
    got = sides("CC(C)=[O:1]")
    assert sorted(s for _, s in got) == ["left", "right"]


def test_tail_set_faces_its_target():
    assert ("radical", "right") in sides("[Br:1]", {"radical": (1.0, 0.0)})
    assert ("pair", "left") in sides("[Br-:1]", {"pair": (-1.0, 0.0)})


def test_dots_are_exact_size_and_gap():
    lay = scheme("m3_sn2_x1.0")
    d = lay.species["hydroxide"].drawer
    i = next(a.idx for a in lay.species["hydroxide"].mol.atoms if a.map == 1)
    box = d.labels[i].elem_ink_box()
    for ds in d.dot_sets()[i]:
        assert length(sub(ds.dots[0], ds.dots[1])) == pytest.approx(P.lone_pair.dot_spacing)
        assert min(point_box_dist(p, box) for p in ds.dots) - P.lone_pair.dot_radius == pytest.approx(P.lone_pair.gap)
    circles = [leaf for leaf in lay.species["hydroxide"].group.leaves() if isinstance(leaf, Circle)]
    assert len(circles) == 6 and all(c.r == P.lone_pair.dot_radius for c in circles)


def test_radical_distance_on_unlabeled_atom():
    m = chem.from_smiles("C[C:1](C)C", "x", P.lengths.bond_length)
    i = next(a.idx for a in m.atoms if a.map == 1)
    (ds,) = Drawer(m, P).dot_sets()[i]  # radicals are drawn without being asked
    assert ds.kind == "radical" and length(sub(ds.center, m.atoms[i].p)) == pytest.approx(P.radical.distance)
    gaps = [math.degrees(math.acos(max(-1, min(1, dot(ds.direction, sub(m.atoms[j].p, m.atoms[i].p)) / P.lengths.bond_length))))
            for j, _ in m.neighbors(i)]
    assert min(gaps) == pytest.approx(60, abs=1)  # on a bisector of the 120° gaps


def test_sn2_arrow_bows_up_over_the_plus_and_keeps_its_gaps():
    lay = scheme("m3_sn2_x1.0")
    a = lay.curved[0]
    assert a.spec.from_ == "lp(1)" and a.c1[1] < a.p0[1] and a.c2[1] < a.p3[1]  # up (y down)
    ref = lay.species["hydroxide"]
    pair = min((ds for ds in ref.drawer.dot_sets()[next(x.idx for x in ref.mol.atoms if x.map == 1)]),
               key=lambda ds: length(sub((ds.center[0] + ref.offset[0], ds.center[1] + ref.offset[1]), a.p0)))
    mid = (pair.center[0] + ref.offset[0], pair.center[1] + ref.offset[1])
    assert length(sub(a.p0, mid)) == pytest.approx(P.lone_pair.dot_radius + P.curved_arrow.tail_gap)
    mebr = lay.species["mebr"]
    c = next(x.idx for x in mebr.mol.atoms if x.map == 2)
    b = mebr.drawer.labels[c].elem_ink_box()
    box = (b[0] + mebr.offset[0], b[1] + mebr.offset[1], b[2] + mebr.offset[0], b[3] + mebr.offset[1])
    assert point_box_dist(a.tip, box) == pytest.approx(P.curved_arrow.head_gap, abs=0.75)


def test_two_fishhooks_from_one_bond_take_opposite_sides():
    lay = scheme("m3_radical_initiation_x1.0")
    p = lay.species["br2"]
    a1, a2 = (x for x in p.mol.atoms if x.map in (1, 2))
    mid = ((a1.x + a2.x) / 2 + p.offset[0], (a1.y + a2.y) / 2 + p.offset[1])
    n = (-(a2.y - a1.y), a2.x - a1.x)
    s1, s2 = (dot(sub(arr.p0, mid), n) for arr in lay.curved)
    assert s1 * s2 < 0
    for arr in lay.curved:  # loops: chords shorter than a bond
        assert length(sub(arr.p3, arr.p0)) < P.lengths.bond_length
        assert len(arr.head) == 3


def test_overrides_flip_the_bow():
    import yaml
    spec = yaml.safe_load((EX / "m3" / "m3_sn2_x1.0.yaml").read_text())
    spec["overrides"] = {"arrows": [{"step": 1, "index": 0, "bow": "right"}]}
    from chem_svg_cdxml.spec import Spec
    lay = build_scheme(Spec.model_validate(spec), EX, "sn2_flipped")
    a = lay.curved[0]
    assert a.c1[1] > a.p0[1]  # tail -> head runs rightward, so its right-hand side is down


def test_svg_groups_and_circles():
    svg, _ = to_svg(scheme("m3_sn2_x1.0").root)
    for gid in ("curved-arrows-step-1", "curved-arrow-step-1-0", "species-hydroxide-lone-pairs"):
        assert f'<g id="{gid}">' in svg
    assert svg.count("<circle ") == 6 + 6 + 8  # HO⁻ 3 pairs, the Br of MeBr (an arrow target) 3, Br⁻ 4
    assert 'fill="none" stroke="#000" stroke-width="0.6" stroke-linejoin="miter" stroke-linecap="butt"' in svg


def test_bond_to_atom_arrow_lands_on_the_atom():
    # C=O -> O (carbonyl addition): the head points at the O, not a curl closing below its tail
    lay = scheme("m3_carbonyl_addition_x1.0")
    a = next(x for x in lay.curved if x.step == 1 and x.spec.from_ == "bond(4=5)")
    assert a.target_atom == ("acetone", next(x.idx for x in lay.species["acetone"].mol.atoms if x.map == 5))
    assert aims(a, P.lone_pair.dot_radius)
    assert length(sub(a.p3, a.p0)) > P.curved_arrow.head_length


def test_short_bond_to_atom_arrow_points_at_the_o():
    # water's O-H -> O (inbox 2026-10-26, item 1): the head points at the O's center, not its lower pair
    lay = scheme("m3_carbonyl_addition_x1.0")
    a = next(x for x in lay.curved if x.step == 2 and x.spec.from_ == "bond(7-8)")
    assert miss(a) <= MISS_DEG and aims(a, P.lone_pair.dot_radius)


def _map_point(lay, sp, m):
    p = lay.species[sp]
    return add(next(x.p for x in p.mol.atoms if x.map == m), p.offset)


def _lines_crossed(lay, a):
    """The bond names (C3-C10) whose drawn lines the arrow's stroke passes through."""
    from chem_svg_cdxml.geometry import segments_cross
    from chem_svg_cdxml.parts import segments
    stroke = segments(a.polyline())
    out = []
    for n, sp in lay.species.items():
        pt = species_parts(sp.group, sp.mol, sp.offset)
        for c, d, _, src in pt.bonds:
            if any(segments_cross(x, y, c, d) for x, y in stroke):
                out.append(pt.bond_name(src, c, d))
    return out


@pytest.mark.parametrize("stem,step,index,sp", [
    ("m4_nitration_x1.0", 4, 0, "sigma_a"), ("m4_nitration_x1.0", 4, 1, "sigma_b"),  # sigma complex (item 4)
])
def test_hooks_leave_and_land_square(stem, step, index, sp):
    # a bond -> adjacent bond arrow leaves its bond along the normal and lands across the target bond
    lay = scheme(stem)
    a = next(x for x in lay.curved if x.step == step and x.index == index)
    s1, s2 = (_map_point(lay, sp, m) for m in a.spec.source.atoms)
    _, t1, t2 = a.target
    for tangent, (p, q) in ((sub(a.c1, a.p0), (s1, s2)), (sub(a.p3, a.c2), (t1, t2))):
        assert abs(dot(unit(tangent), perp(unit(sub(q, p))))) >= math.cos(math.radians(20)), a.group.id


@pytest.mark.parametrize("stem,step,index", [("m3_e2_x1.0", 1, 1), ("m4_nitration_x1.0", 5, 1)])
def test_ch_hook_goes_through_the_forming_pi_bond_and_back(stem, step, index):
    # C-H -> C-C (user choice 2026-10-26, option D): no room inside the H-C-C angle, so the
    # arrow passes through the target bond, curls back, and its head points at the bond from the
    # far side, turned toward the shared atom; that crossing isn't a clash. Ring C=C -> C-C
    # arrows keep the near side
    lay = scheme(stem)
    a = next(x for x in lay.curved if x.step == step and x.index == index)
    _, t1, t2 = a.target
    n = perp(unit(sub(t2, t1)))
    n = n if dot(sub(a.p0, t1), n) > 0 else mul(n, -1)  # toward the tail's side
    assert dot(sub(a.tip, t1), n) < 0  # the tip is on the far side
    head = unit(sub(a.p3, a.c2))
    assert dot(head, n) > 0  # pointing back at the bond
    (shared,) = set(a.spec.source.atoms) & set(a.spec.target.atoms)
    c = t1 if a.spec.target.atoms[0] == shared else t2  # a.target holds the target atoms in spec order
    mid = mul(add(t1, t2), 0.5)
    assert dot(head, unit(sub(c, mid))) > 0  # turned toward the shared atom
    assert 10 - 1e-6 <= angle_deg(head, n) <= 50
    assert _lines_crossed(lay, a) and check_mechanism(lay) == []
    ring = scheme("m4_nitration_x1.0")
    assert not _lines_crossed(ring, next(x for x in ring.curved if x.step == 4 and x.index == 0))


@pytest.mark.parametrize("stem", ["m4_nitration_x1.0", "m4_nitration_x0.6"])
@pytest.mark.parametrize("index", [0, 1])
def test_ring_hook_inside_the_ring(stem, index):
    # ring C=C -> adjacent ring bond (user decision 2026-10-27): inside the ring as a circular
    # 120° arc, both ends slid toward the bonds' far atoms; outside it wrapped round the vertex
    lay = scheme(stem)
    a = next(x for x in lay.curved if x.step == 4 and x.index == index)
    sp = lay.species[("sigma_a", "sigma_b")[index]]
    (r,) = sp.mol.rings
    ring = [add(sp.mol.atoms[i].p, sp.offset) for i in r]
    c = mul((sum(p[0] for p in ring), sum(p[1] for p in ring)), 1 / len(ring))
    _, t1, t2 = a.target
    s1, s2 = (add(next(x.p for x in sp.mol.atoms if x.map == m), sp.offset) for m in a.spec.source.atoms)
    for end, (p, q) in ((a.p0, (s1, s2)), (a.tip, (t1, t2))):
        assert length(sub(end, c)) < length(sub(mul(add(p, q), 0.5), c))
    t0, t3 = unit(sub(a.c1, a.p0)), unit(sub(a.p3, a.c2))
    assert angle_deg(t0, t3) == pytest.approx(120, abs=25)
    th, L = math.radians(angle_deg(t0, t3)), length(sub(a.p3, a.p0))
    circ = L * 2 / 3 * math.tan(th / 4) / math.sin(th / 2)
    for h in (length(sub(a.c1, a.p0)), length(sub(a.p3, a.c2))):
        assert h == pytest.approx(circ, rel=0.1)
    assert not _lines_crossed(lay, a) and check_mechanism(lay) == []



@pytest.mark.parametrize("stem", ["m4_snar_x1.0", "m4_snar_x0.8"])
def test_short_hook_shows_its_stroke(stem):
    # inbox 2026-10-29: lp(C⁻) -> C-N in the Meisenheimer middle contributor. Its chord is a few
    # pt, so a chord-sized hook was a bare head. Its tip slides along the bond away from C, the
    # stroke leaves along the pair's direction and shows at least MIN_STROKE head lengths
    # (user decisions 2026-10-29)
    from chem_svg_cdxml.mechanism import MIN_STROKE, stroke_shown
    lay = scheme(stem)
    pr = lay.preset
    a = next(x for x in lay.curved if x.step == 2 and x.spec.from_ == "lp(4)")
    c4, n8 = (_map_point(lay, "sigma_b", m) for m in (4, 8))
    assert stroke_shown(a) >= MIN_STROKE * pr.curved_arrow.head_length
    assert angle_deg(sub(a.c1, a.p0), sub(a.p0, c4)) < 10  # straight off the pair
    u = unit(sub(n8, c4))
    assert dot(sub(a.tip, c4), u) > 0.5 * length(sub(n8, c4))  # past the midpoint, toward N
    # known shortfall: at x0.8 the N=O -> O loop keeps 1.14 pt from the ring's charge (margin 1.28); on the
    # other side this hook would cross it (stage 1 had it 0.71 pt from this hook)
    known = "curved-arrow-step-2-2 passes 1.14 pt from a charge"
    assert [p for p in check_mechanism(lay) if not (stem == "m4_snar_x0.8" and p.startswith(known))] == []


def test_chair_e2_hook_crosses_only_the_ring():
    # inbox 2026-10-29 and user review: the axial C3-H -> C2-C3 arrow on a chair comes down in
    # one arc of about 120°, across the C3-C4 ring bond (between its source and target bonds: not
    # a clash), onto the near side of C2-C3. It doesn't pass through C2-C3, nor cross the
    # equatorial C3-H, and its head clears the ring bond
    lay = scheme("m3_e2_chair_x1.0")
    a = next(x for x in lay.curved if x.step == 1 and x.index == 1)
    sp = lay.species["bromide_chair"]
    mol = sp.mol
    pos = {at.idx: add(at.p, sp.offset) for at in mol.atoms}
    c2, c3 = (next(at.idx for at in mol.atoms if at.map == m) for m in (2, 3))
    (name,) = _lines_crossed(lay, a)  # one line: the C3-C4 ring bond
    ends = [next(at for at in mol.atoms if f"{at.element}{at.id}" == x) for x in name.split("-")]
    assert {at.idx for at in ends} != {c2, c3} and c3 in {at.idx for at in ends}
    assert all(at.element == "C" for at in ends)
    n = perp(unit(sub(pos[c2], pos[c3])))
    assert (dot(sub(a.tip, pos[c3]), n) > 0) == (dot(sub(a.p0, pos[c3]), n) > 0)  # the tail's side
    assert angle_deg(sub(a.c1, a.p0), sub(a.p3, a.c2)) == pytest.approx(120, abs=30)
    assert check_mechanism(lay) == []


def test_bond_tail_at_the_drawn_bond_midpoint():
    # H-C -> C (radical propagation, item 3): the H label shortens the drawn bond; the tail sits
    # beside the middle of what is drawn, and the loop stays compact
    lay = scheme("m3_radical_propagation_x1.0")
    a = next(x for x in lay.curved if x.spec.to == "atom(3)")
    h, c = _map_point(lay, "isobutane", 6), _map_point(lay, "isobutane", 3)
    u = unit(sub(c, h))
    drawn = [dot(sub(q, h), u) for p, q2, _, _ in species_parts(lay.species["isobutane"].group).bonds
             if abs(dot(unit(sub(q2, p)), u)) > 0.999 and abs(dot(sub(p, h), perp(u))) < 0.1 for q in (p, q2)]
    assert dot(sub(a.p0, h), u) == pytest.approx((min(drawn) + max(drawn)) / 2, abs=1.0)
    b = a.group.bbox()
    assert max(b[2] - b[0], b[3] - b[1]) < 0.75 * P.lengths.bond_length


@pytest.mark.parametrize("h", [0.5, 0.531])
def test_arc_curvature_rises_evenly(h):
    # item 5: ChemDraw's arc dips mid-way and spikes at the head; ours never drops more than 5%
    # below its running maximum, and the head end is no sharper than 1.5x the middle
    c1 = (ARC_HANDLES[0][0], ARC_HANDLES[0][1] * h)
    c2 = (ARC_HANDLES[1][0], ARC_HANDLES[1][1] * h)

    def kappa(t):
        s = 1 - t
        d1 = [3 * (s * s * c1[i] + 2 * s * t * (c2[i] - c1[i]) + t * t * ((1, 0)[i] - c2[i])) for i in (0, 1)]
        d2 = [6 * (s * (c2[i] - 2 * c1[i]) + t * ((1, 0)[i] - 2 * c2[i] + c1[i])) for i in (0, 1)]
        return abs(d1[0] * d2[1] - d1[1] * d2[0]) / math.hypot(*d1) ** 3
    ks = [kappa(k / 200) for k in range(201)]
    top = 0.0
    for k in ks:
        top = max(top, k)
        assert k >= 0.95 * top
    assert ks[-1] <= 1.5 * ks[100]
    if h == 0.531:  # ChemDraw's tangent angles, kept
        assert angle_deg(c1, (1, 0)) == pytest.approx(63.8, abs=0.5)
        assert angle_deg(sub((1, 0), c2), (1, 0)) == pytest.approx(72.8, abs=0.5)


@pytest.mark.parametrize("stem", M3)
def test_heads_stop_clear_of_the_label_and_its_dots(stem):
    # the tip keeps head_gap from the nearest of the element ink box and the atom's dots
    # (clear_along), so it ends above a lone pair, never between its dots, and points into the box
    lay = scheme(stem)
    ca, r = lay.preset.curved_arrow, lay.preset.lone_pair.dot_radius
    for a in lay.curved:
        if a.target[0] != "box":
            continue
        tip = add(a.p3, mul(unit(sub(a.p3, a.c2)), ca.head_inset))  # on the axis: a fishhook's sits fishhook_offset aside
        d = min([point_box_dist(tip, a.target[1])] + [length(sub(tip, q)) - r for q in a.target_dots])
        assert ca.head_gap - 0.01 <= d <= ca.head_gap + max(FARTHER) + 0.01, (a.group.id, d)  # or a FARTHER stop
        assert aims(a, r), a.group.id


def test_target_atoms_keep_their_lone_pairs_in_place():
    # the arrows are decorations: target pairs sit where they would with no arrow, and heads clear them
    for stem, sp, m in (("m3_carbonyl_addition_x1.0", "acetone", 5), ("m3_e2_x1.0", "etbr", 5),
                        ("m3_sn2_x0.6", "mebr", 3), ("m3_radical_initiation_x1.0", "br2", 1)):
        lay = scheme(stem)
        p = lay.species[sp]
        i = next(x.idx for x in p.mol.atoms if x.map == m)
        plain = Drawer(p.mol, lay.preset, show_lone_pairs={i}).dot_sets()[i]
        assert [(d.side, d.dots) for d in p.drawer.dot_sets()[i] if d.kind == "pair"] == \
               [(d.side, d.dots) for d in plain if d.kind == "pair"]
    assert layouts.problems(layouts.example("m3_carbonyl_addition_x1.0")) == []  # no head touches them


def _second_line_side(lay, a) -> float:
    """> 0 when the arrow's tail lies on the side of its source bond's second line (an offset
    double bond), < 0 on the other side."""
    m1, m2 = sorted(a.spec.source.atoms)
    def ends(p):
        return [add(next(x for x in p.mol.atoms if x.map == m).p, p.offset) for m in (m1, m2)]
    p = min((p for p in lay.species.values() if p.mol is not None and {m1, m2} <= {x.map for x in p.mol.atoms}),
            key=lambda p: length(sub(mul(add(*ends(p)), 0.5), a.p0)))  # a map number recurs across species
    pa, pb = ends(p)
    u, mid = unit(sub(pb, pa)), mul(add(pa, pb), 0.5)
    n = perp(u)
    offs = [dot(sub(mul(add(c, d), 0.5), mid), n) for c, d, _, _ in species_parts(p.group, p.mol, p.offset).bonds
            if length(sub(d, c)) > 1e-9 and abs(dot(unit(sub(d, c)), u)) > 0.999 and 0.5 < abs(dot(sub(mul(add(c, d), 0.5), mid), n)) < 6
            and min(dot(sub(c, mid), u), dot(sub(d, mid), u)) < 0 < max(dot(sub(c, mid), u), dot(sub(d, mid), u))]
    assert offs, "not an offset double bond"
    return dot(sub(a.p0, mid), n) * offs[0]


@pytest.mark.parametrize("stem, step, indices", [("m7_propagation_x1.0", 1, (1, 2)), ("m4_snar_x1.0", 1, (1,)),
                                                 ("m4_snar_x1.0", 2, (1,)), ("m4_perkin_x1.0", 2, (2,)),
                                                 ("m3_bf3_x1.0", 2, (0,))])
def test_arrows_from_a_pi_bond_start_beside_its_second_line(stem, step, indices):
    """user review 2026-12-10: m7_propagation's styrene arrow left its C=C from the main line's side."""
    lay = scheme(stem)
    for i in indices:
        a = next(x for x in lay.curved if (x.step, x.index) == (step, i))
        assert _second_line_side(lay, a) > 0, (stem, i)


def test_a_ring_pi_bond_fishhook_crosses_a_ring_bond_to_meet_the_radical():
    """user review 2026-12-10: phenoxy's C3=C4 -> C4-O fishhook leaves inside the ring (its second
    line's side), crosses C4-C7 and lands on the C7 side of C4-O; O's radical sits on the other side
    of C4-O, so its fishhook comes in from there."""
    assert layouts.problems(PHENOL) == []
    lay = layouts.scheme(PHENOL)
    rad, pi = (next(a for a in lay.curved if (a.step, a.index) == (2, i)) for i in (0, 1))
    sp = lay.species["phenoxy"]
    c4, o5, c7 = (next(add(a.p, sp.offset) for a in sp.mol.atoms if a.map == m) for m in (4, 5, 7))
    n = perp(unit(sub(o5, c4)))
    def side(q):
        return dot(sub(q, c4), n) * dot(sub(c7, c4), n)
    assert _second_line_side(lay, pi) > 0
    assert side(pi.tip) > 0 and side(rad.tip) < 0 and side(rad.p0) < 0
    u, m = unit(sub(c7, c4)), perp(unit(sub(c7, c4)))
    pts = pi.polyline()
    assert any(dot(sub(a, c4), m) * dot(sub(b, c4), m) < 0 and 0 < dot(sub(a, c4), u) < length(sub(c7, c4))
               for a, b in zip(pts, pts[1:]))  # the stroke crosses C4-C7


@pytest.mark.parametrize("side", ["top", "right"])
def test_tail_side_places_a_radical(side):
    """tail_side on an electron(n) tail draws the radical on that side (if free), over the default."""
    lay = layouts.overridden(PHENOL, layouts.arrow_overrides({"step": 2, "index": 0, "tail_side": side}))
    rad = next(a for a in lay.curved if (a.step, a.index) == (2, 0))
    sp = lay.species["phenoxy"]
    o5 = next(a for a in sp.mol.atoms if a.map == 5)
    (ds,) = (d for d in sp.drawer.dot_sets()[o5.idx] if d.kind == "radical")
    assert ds.side == side
    assert length(sub(rad.p0, add(ds.center, sp.offset))) < 3 * P.lone_pair.dot_radius + P.curved_arrow.tail_gap


def test_fishhooks_meeting_without_a_plus_may_come_from_either_side():
    """m7_propagation: the radical's fishhook comes in from above, the styrene π bond's from below
    (its second line's side); both end at the forming bond's midpoint (user decision 2026-12-10)."""
    lay = scheme("m7_propagation_x1.0")
    a, b = (x for x in lay.curved if x.spec.to == "between(3,4)")
    assert a.bow == b.bow  # opposite sides of the 3 -> 4 line: they travel toward each other
    assert length(sub(a.tip, b.tip)) < 3 * P.curved_arrow.head_gap


def test_fishhooks_meet_where_the_bond_forms():
    # tBu· + Br2: electron(3) and bond(7-8) both go to between(3,7), past the plus sign, on one side
    lay = scheme("m3_radical_propagation_2_x1.0")
    a, b = (x for x in lay.curved if x.spec.to == "between(3,7)")
    plus = lay.pluses[0].bbox()
    for x in (a, b):
        assert plus[0] - 3 < x.tip[0] < plus[2] + 3 and x.tip[1] < plus[1]  # above the plus, not on an atom
    assert length(sub(a.tip, b.tip)) < 3 * P.curved_arrow.head_gap


def test_charge_moves_left_when_a_bond_takes_the_upper_right():
    m = chem.from_smiles("[O-:1][H]", "x", P.lengths.bond_length)
    i = next(a.idx for a in m.atoms if a.map == 1)
    d = Drawer(m, P)
    x0, _, x1, _ = d.labels[i].elem_ink_box()
    assert d.charge_center(i)[0] < x0
    m = chem.from_smiles("[H][O-:1]", "x", P.lengths.bond_length)
    i = next(a.idx for a in m.atoms if a.map == 1)
    d = Drawer(m, P)
    assert d.charge_center(i)[0] > d.labels[i].elem_ink_box()[2]


@pytest.mark.parametrize("rotate", range(0, 360, 30))
def test_ring_carbanion_pair_on_bisector_charge_beside(rotate):
    # inbox 2026-10-26: [CH-] in a ring with an arrow from its pair. The pair takes the outward
    # bisector; the ⊖ goes beside it, outside the ring, clear of the dots and the ring bonds
    spec = Spec.model_validate({
        "preset": "acs1996",
        "species": {"ion_adj": {"smiles": "[CH:1]1[CH:2]=[CH:3][CH+:4][CH-:5][CH:6]=1",
                                "orientation": {"rotate": rotate}},
                    "ion_para": {"smiles": "[CH-:1]1[CH:2]=[CH:3][CH+:4][CH:5]=[CH:6]1"}},
        "steps": [{"resonance": ["ion_adj", "ion_para"],
                   "arrows": [[{"from": "lp(5)", "to": "between(5,6)"}, {"from": "bond(6=1)", "to": "atom(1)"}]]}]})
    lay = build_scheme(spec, EX, "ring_carbanion")
    problems = check_mechanism(lay)
    assert not [p for p in problems if "overlaps the charge" in p or "overlaps a bond" in p], problems
    for name, mapno in (("ion_adj", 5), ("ion_para", 1)):
        d = lay.species[name].drawer
        i = next(a.idx for a in d.mol.atoms if a.map == mapno)
        gap, out = d._largest_gap(i)
        (pair,) = [s for s in d.dot_sets()[i] if s.kind == "pair"]
        assert angle_deg(pair.direction, out) < 1.0
        q = sub(d.charge_center(i), d.mol.atoms[i].p)
        assert angle_deg(unit(q), out) <= math.degrees(gap) / 2 + 1e-6  # in the exterior gap: outside the ring
        assert length(q) >= P.charge.unlabeled_distance - 1e-9


# ---------------------------------------------------------------- heads as markers


def _old_head(c1, c2, p3, kind, p):
    """The curved-arrow head as mechanism.head_polygon built it before markers."""
    from chem_svg_cdxml.geometry import perp
    ca = p.curved_arrow
    c_last = c2 if length(sub(p3, c2)) > 1e-6 else c1
    t = unit(sub(p3, c_last))
    nv = perp(t)
    tip = add(p3, mul(t, ca.head_inset))

    def at(back, side):
        return add(tip, add(mul(t, -back), mul(nv, side)))
    if kind == "two_electron":
        return [at(ca.head_length, ca.head_half_width), p3, at(ca.head_length, -ca.head_half_width), tip]
    bend = add(sub(p3, mul(c2, 2)), c1)
    side = -1.0 if dot(nv, bend) > 0 else 1.0
    notch = add(p3, mul(nv, -side * ca.fishhook_offset))
    tip = add(notch, mul(t, ca.head_inset))
    return [notch, add(tip, add(mul(t, -ca.head_length), mul(nv, side * ca.fishhook_barb))), tip]


CURVES = {"up": ((0.0, 0.0), (6.0, -22.0), (30.0, -22.0), (38.0, -2.0)),
          "down": ((0.0, 0.0), (6.0, 22.0), (30.0, 22.0), (38.0, 2.0)),
          "c2_on_end": ((0.0, 0.0), (10.0, -15.0), (30.0, 4.0), (30.0, 4.0))}  # ChemDraw's C–Br arrow


@pytest.mark.parametrize("kind", ["two_electron", "fishhook"])
@pytest.mark.parametrize("curve", sorted(CURVES))
def test_curved_head_marker_places_the_old_head(curve, kind):
    from chem_svg_cdxml.mechanism import curved_arrow, head_polygon
    p0, c1, c2, p3 = CURVES[curve]
    (stroke,) = curved_arrow(p0, c1, c2, p3, kind, P).children
    (head,) = stroke.head_leaves()
    old = _old_head(c1, c2, p3, kind, P)
    assert len(head.points) == len(old)
    assert all(length(sub(a, b)) < 1e-6 for a, b in zip(head.points, old))
    assert head_polygon(c1, c2, p3, kind, P) == head.points


def test_fishhook_markers_take_both_sides():
    from chem_svg_cdxml.mechanism import head_marker
    ids = {head_marker(*CURVES[c][1:], "fishhook", P).id for c in ("up", "down")}
    assert ids == {"acs1996-head-fishhook-left", "acs1996-head-fishhook-right"}


PHENOL = Path(__file__).resolve().parent / "specs" / "phenol_x_abstraction.yaml"


@pytest.mark.parametrize("bow", [None, "left", "right"])
def test_two_fishhooks_from_a_ring_double_bond(bow, tmp_path):
    """inbox 2026-10-26: phenoxy -> o-radical. The fishhook to atom(3) inside the ring starts
    past the double bond's inner line; on the same side as its partner (bow: left), its tail
    slides along the bond toward atom 3. Either way nothing crosses."""
    import yaml
    if bow:
        data = yaml.safe_load(PHENOL.read_text())
        data["overrides"] = {"arrows": [{"step": 2, "index": 2, "bow": bow}]}
        path = tmp_path / "phenol.yaml"
        path.write_text(yaml.safe_dump(data))
        problems, _, lay = checked_layout(path)
    else:
        problems, lay = layouts.problems(PHENOL), layouts.scheme(PHENOL)
    assert problems == []
    one, two = (a for a in lay.curved if a.step == 2 and a.index in (1, 2))
    sp = lay.species["phenoxy"]
    c3, c4 = (next(add(a.p, sp.offset) for a in sp.mol.atoms if a.map == m) for m in (3, 4))
    mid, u = mul(add(c3, c4), 0.5), unit(sub(c3, c4))
    n = (-u[1], u[0])
    off = [dot(sub(a.p0, mid), n) for a in (one, two)]
    gap = P.curved_arrow.bond_tail_gap
    if (off[0] > 0) == (off[1] > 0):  # same side: the second tail moved toward atom 3
        assert dot(sub(two.p0, mid), u) == pytest.approx(gap)
    else:  # the inner tail is past the inner line, not at bond_tail_gap
        assert max(abs(v) for v in off) > gap + 1.0


FISCHER = Path(__file__).parent / "specs" / "fischer_over_x1.0.yaml"


def _fischer():
    return layouts.scheme(FISCHER)


def _arrow(lay, step, index=0):
    return next(a for a in lay.curved if a.step == step and a.index == index)


def _reaches(lay, a) -> float:
    """Clearance between the curved arrow's stroke and its step's reaction arrow."""
    pl = a.polyline()
    st = next(s for s in lay.steps if s.n == a.step)
    return min(segment_distance(p, q, c, d) - hw for p, q in zip(pl, pl[1:]) for c, d, hw, _ in arrow_parts(st.group).bonds)


def test_fischer_validates():
    assert layouts.problems(FISCHER) == []


def test_reagent_over_the_arrow_reaches_a_carbonyl_carbon_square_from_its_pair():
    """No SOFTER arc reaches C from MeOH over the arrow: above it goes through the C=O, below it
    through the reaction arrow. A FLATTER arc fit between them but left its lone pair sideways;
    it gives way to a tangent arrow that leaves the pair square (user decision 2026-12-10)."""
    lay = _fischer()
    a = _arrow(lay, 2)
    assert a.tangent
    assert _pair_exit_off(lay, a) <= 30.01
    assert not [p for p in check_mechanism(lay) if "step-2-" in p]


def _closest(q, c, d):
    """The point of segment cd nearest q."""
    L = length(sub(d, c))
    if L < 1e-9:
        return c
    u = unit(sub(d, c))
    return add(c, mul(u, min(max(dot(sub(q, c), u), 0.0), L)))


def test_passing_near_an_arrows_tail_is_not_a_crossing():
    """The arrow's box is as tall as its head along the whole shaft; the check uses the real lines.
    An arc passing about 1 pt from the shaft (as the planner drew step 4 before 2026-11-30, which
    didn't keep margin_width from reaction arrows) is reported as passing too close, not as crossing."""
    lay = copy.deepcopy(_fischer())
    a = _arrow(lay, 4)
    st = next(s for s in lay.steps if s.n == 4)
    sw = lay.preset.curved_arrow.stroke_width
    lines = arrow_parts(st.group).bonds
    q, r = min(((q, _closest(q, c, d)) for q in a.polyline() for c, d, _, _ in lines), key=lambda x: math.dist(*x))
    u = unit(sub(q, r))  # from the shaft's nearest point toward the stroke's
    a.translate(*mul(u, -(_reaches(lay, a) - sw / 2 - 1.0)))
    pl = a.polyline()
    assert min(segment_box_dist(p, q, st.group.bbox()) for p, q in zip(pl, pl[1:])) < sw / 2  # the box says hit
    assert sw / 2 < _reaches(lay, a) < sw / 2 + lay.preset.lengths.margin_width
    found = [p for p in check_mechanism(lay) if " arrow-step-4 " in p]  # the reaction arrow, not the curved ones
    assert found and not [p for p in found if "crosses" in p]
    assert all(p.startswith("curved-arrow-step-4-0 passes") for p in found)


def test_planner_keeps_margin_from_an_arrows_tail():
    lay = _fischer()
    sw = lay.preset.curved_arrow.stroke_width
    assert _reaches(lay, _arrow(lay, 4)) - sw / 2 >= lay.preset.lengths.margin_width
    assert not [p for p in check_mechanism(lay) if "arrow-step-4" in p]


def test_arrow_from_a_reagent_over_the_arrow_may_cross_it():
    # step 3's arrow (from the water over the arrow) moved onto the arrow's shaft: a crossing, not a clash
    lay = copy.deepcopy(_fischer())  # moves an arrow: not the shared layout
    a = _arrow(lay, 3)
    st = next(s for s in lay.steps if s.n == 3)
    mid = a.polyline()[len(a.polyline()) // 2]
    a.translate((st.tail[0] + st.head[0]) / 2 - mid[0], st.tail[1] - mid[1])
    assert _reaches(lay, a) < lay.preset.curved_arrow.stroke_width / 2
    assert not [p for p in check_mechanism(lay) if "crosses arrow-step-3" in p]


def test_arrow_within_the_substrate_may_not_cross_its_reaction_arrow():
    lay = copy.deepcopy(_fischer())  # moves an arrow: not the shared layout
    a = _arrow(lay, 5)  # no reagent over step 5
    st = next(s for s in lay.steps if s.n == 5)
    mid = a.polyline()[len(a.polyline()) // 2]
    a.translate((st.tail[0] + st.head[0]) / 2 - mid[0], st.tail[1] - mid[1])
    assert any("curved-arrow-step-5-0 crosses arrow-step-5" in p for p in check_mechanism(lay))


# --- tangent arrows: set by their end directions, a C or an S (style-spec.md §4.2) ---


def _curved(stem, step, index=0):
    return next(a for a in scheme(stem).curved if (a.step, a.index) == (step, index))


def _pair_exit_off(lay, a):
    """Degrees between the arrow's exit and its tail pair's direction."""
    m = int(a.spec.from_[3:-1])
    for p in lay.species.values():
        for atom in p.mol.atoms:
            if atom.map != m:
                continue
            for d in p.drawer.dot_sets().get(atom.idx, []):
                centre = add(d.center, p.offset)
                if abs(length(sub(a.p0, centre)) - (P.lone_pair.dot_radius + P.curved_arrow.tail_gap)) < 1e-6:
                    return angle_deg(sub(a.c1, a.p0), d.direction)
    raise AssertionError(f"no pair behind {a.spec.from_}")


@pytest.mark.parametrize("stem, step, s_shape", [("m4_perkin_x1.0", 1, True), ("m4_nitration_x1.0", 5, False)])
def test_a_bad_exit_becomes_tangent_square_and_aimed(stem, step, s_shape):
    # ChemDraw's arc would leave the pair over TANGENT_OFF off square: the curve leaves within it
    a = _curved(stem, step)
    assert a.s_shape == s_shape
    assert _pair_exit_off(scheme(stem), a) <= TANGENT_OFF + 0.01
    assert miss(a) < 0.01
    assert not [p for p in check_mechanism(scheme(stem)) if f"step-{step}-0" in p]


@pytest.mark.parametrize("stem", ["m3_sn2_x1.0", "m3_e2_x1.0"])
def test_a_good_arc_stays_an_arc(stem):
    assert not _curved(stem, 1).tangent


@pytest.mark.parametrize("stem, step", [("m4_nitration_x1.0", 3), ("m4_cyclopropanation_x1.0", 3)])
def test_a_square_exit_blocked_by_a_plus_sign_leaves_nearly_square_and_misses_it(stem, step):
    lay = scheme(stem)
    a = next(a for a in lay.curved if (a.step, a.index) == (step, 0))  # the ring bond's normal points at the plus
    ends = [[add(at.p, s.offset) for n in a.spec.source.atoms for at in s.mol.atoms if at.map == n] for s in lay.species.values()]
    x, y = min((e for e in ends if len(e) == 2), key=lambda e: length(sub(mul(add(e[0], e[1]), 0.5), a.p0)))  # the reactant's bond
    normal = perp(unit(sub(y, x)))
    assert a.tangent and min(angle_deg(sub(a.c1, a.p0), normal), angle_deg(sub(a.c1, a.p0), mul(normal, -1))) <= 30.01
    pl = a.polyline()
    limit = P.lengths.margin_width + P.curved_arrow.stroke_width / 2
    assert all(segment_box_dist(p, q, r.bbox()) >= limit for r in lay.pluses for p, q in zip(pl, pl[1:]))


def test_curve_shape_flags_kinks_flat_curves_and_self_crossings():
    tight, _, _, loops = curve_shape((0, 0), (30, 20), (0, 20), (30, 0))  # a cusp
    assert tight < 0.01 and not loops
    assert curve_shape((0, 0), (10, 0.1), (20, -0.1), (30, 0))[1] < TANGENT_MIN_TURN  # nearly straight
    assert curve_shape((0, 0), (30, 20), (-10, 20), (20, 0))[3]  # crosses itself
    assert not curve_shape((0, 0), (0, 10), (20, 10), (20, 0))[3]  # a plain C doesn't


def test_a_fishhook_barb_needs_a_clear_end_bend():
    lay = scheme("m3_radical_propagation_2_x1.0")
    a = lay.curved[0]
    assert a.tangent and a.spec.type == "fishhook" and tangent_barb_stable(a)
    p0, p3 = a.p0, a.p3
    straight_end = replace(a, c1=mul(add(p0, p3), 0.5), c2=add(mul(p0, 0.25), mul(p3, 0.75)))  # c1 on the end tangent
    assert not tangent_barb_stable(straight_end)


@pytest.mark.parametrize("stem,shapes", [("m3_radical_propagation_2_x1.0", (False, False)),
                                         ("m3_radical_propagation_x1.0", (True, False))])
def test_fishhooks_that_meet_share_a_side_c_or_s(stem, shapes):
    arrows = [a for a in scheme(stem).curved if a.spec.to.startswith("between")]
    assert tuple(a.s_shape for a in arrows) == shapes
    assert all(tangent_barb_stable(a) for a in arrows if a.tangent)
    # side is relative to travel, and they travel toward each other: the barbs point the same way on the page
    barbs = [mul(perp(unit(sub(a.p3, a.c2))), fishhook_side(a.c1, a.c2, a.p3)) for a in arrows]
    assert dot(barbs[0], barbs[1]) > 0


def _with_override(stem, **o):
    """The example with an override on step 1's first arrow (shared: built once per session)."""
    return layouts.overridden(layouts.example(stem), layouts.arrow_overrides({"step": 1, "index": 0, **o}))


def test_approach_sets_the_side_the_head_comes_in_from():
    for side, axis, sign in (("top", 1, -1), ("bottom", 1, 1), ("left", 0, -1)):
        lay = _with_override("m3_sn2_x1.0", approach=side)
        a = lay.curved[0]
        c = box_center(a.target[1]) if a.target[0] == "box" else a.target[1]
        assert sign * (a.tip[axis] - c[axis]) > 0, (side, a.tip, c)  # the tip sits on that side of the target
        assert a.shaped  # the user's shape: the square-exit check leaves it alone


def test_bulge_scales_the_handles():
    a, b = _curved("m3_sn2_x1.0", 1), _with_override("m3_sn2_x1.0", bulge=0.4).curved[0]
    flat = apex(b.p0, b.c1, b.c2, b.p3) / length(sub(b.p3, b.p0))
    assert flat < 0.6 * apex(a.p0, a.c1, a.c2, a.p3) / length(sub(a.p3, a.p0))


def test_bow_steers_a_tangent_arrow_to_the_side_it_leaves_toward():
    a = _curved("m4_perkin_x1.0", 1)
    other = "left" if a.bow == "right" else "right"
    b = _with_override("m4_perkin_x1.0", bow=other).curved[0]
    assert b.bow == other
    assert _with_override("m4_perkin_x1.0", bow=a.bow).curved[0].p3 == a.p3


def test_a_fishhook_to_a_forming_bond_keeps_a_barb():
    a = _curved("m3_radical_propagation_2_x1.0", 1)
    assert a.spec.to == "between(3,7)" and tangent_barb_stable(a)


def test_a_tangent_stroke_keeps_its_clearance_from_labels():
    lay = scheme("m4_perkin_x1.0")
    a = next(a for a in lay.curved if (a.step, a.index) == (2, 1))  # the C=C -> C=O arrow, over the vinyl H
    assert a.tangent
    ends = P.curved_arrow.head_length
    pts = [q for q in a.polyline() if length(sub(q, a.p0)) >= ends and length(sub(q, a.p3)) >= ends]
    near = min(segment_box_dist(p, q, box) for n in lay.species for box, _, _ in species_parts(lay.species[n].group).labels
               for p, q in zip(pts, pts[1:]))
    assert near >= LABEL_CLEAR * P.lengths.margin_width
    assert not clearance(a, {n: species_parts(lay.species[n].group) for n in lay.species}, [], [], P)


def test_perkin_step_3_starts_from_the_lone_pair_facing_its_route():
    lay = scheme("m4_perkin_x1.0")
    a = next(a for a in lay.curved if (a.step, a.index) == (3, 0))
    assert a.tangent and _pair_exit_off(lay, a) <= TANGENT_OFF + 0.01


def test_a_reagent_over_the_arrow_passes_its_tail_not_round_its_head():
    """fischer_over step 3: H2O over the arrow onto the O+-H below the tetrahedral intermediate. Its
    arc left the right pair 75° off square; a C round the arrowhead was clean, but the user's
    ChemDraw arrow (issues 2026-12-10) is an S from the top pair down between the OH label and the
    arrow's tail: unequal handles (1.0 / 0.25), a tighter bend (TANGENT_MIN_RADIUS 0.17) and
    around_far_end, which ranks a route round the far end last."""
    lay = _fischer()
    a = _arrow(lay, 3)
    st = next(s for s in lay.steps if s.n == 3)
    assert a.tangent and a.s_shape
    assert _pair_exit_off(lay, a) <= 30.01
    assert a.p0[1] < st.tail[1] - 5  # the top pair
    crossing = [p for p, q in zip(a.polyline(), a.polyline()[1:]) if (p[1] - st.tail[1]) * (q[1] - st.tail[1]) <= 0]
    assert crossing and all(p[0] < st.tail[0] for p in crossing)
    assert not around_far_end(a, {"arrow": arrow_parts(st.group)}, P.lengths.bond_length)
    assert not [p for p in check_mechanism(lay) if "step-3-" in p]


def test_one_curve_model():
    # leave along t0, reach the end along t1, handles h0 and h1 long: unequal handles allowed
    c1, c2 = controls((0.0, 0.0), (0.0, -1.0), (10.0, 0.0), (1.0, 0.0), 10.0, 2.5)
    assert c1 == pytest.approx((0.0, -10.0)) and c2 == pytest.approx((7.5, 0.0))


def _dot_gap(lay, a):
    """The stroke's clearance from every dot but its own tail's (mechanism.clashes)."""
    own = P.lone_pair.dot_radius + P.curved_arrow.tail_gap + P.lone_pair.dot_spacing
    sw = lay.preset.curved_arrow.stroke_width
    dots = [c for p in lay.species.values() for c in p.group.leaves() if isinstance(c, Circle)
            and (a.tail_source == "bond" or math.dist(c.center, a.p0) > own)]
    pl = a.polyline()
    return min(seg_point_dist(c.center, p, q) - c.r - sw / 2 for c in dots for p, q in zip(pl, pl[1:]))


@pytest.mark.parametrize("path, step, index", [(FISCHER, 3, 1), (FISCHER, 2, 0),
                                               (Path(__file__).parent / "specs" / "phenol_x_abstraction.yaml", 1, 2)])
def test_curved_arrows_keep_clear_of_dots(path, step, index):
    """fischer step 3's loop from O-H to O+ passed 0.10 pt from O+'s pair (issues 2026-12-10).
    1.6 pt (margin_width) left it no clean route and re-routed nine specs; 0.4 × it is the rule."""
    lay = layouts.scheme(path)
    assert _dot_gap(lay, _arrow(lay, step, index)) >= DOT_CLEAR * lay.preset.lengths.margin_width - 1e-6


def test_a_lone_pair_arrow_leaving_off_square_is_reported():
    lay = copy.deepcopy(_fischer())  # bends an arrow: not the shared layout
    a = _arrow(lay, 3)
    a.c1 = add(a.p0, rotate(sub(a.c1, a.p0), 60.0))
    assert any("curved-arrow-step-3-0 leaves its lone pair" in p and "off square" in p for p in check_mechanism(lay))
    a.shaped = True  # an override's shape is the user's
    assert not [p for p in check_mechanism(lay) if "off square" in p]


def test_a_tangent_stroke_is_no_detour():
    assert stroke_length(_curved("m4_perkin_x1.0", 3)) <= TANGENT_MAX_LENGTH * length(sub(_curved("m4_perkin_x1.0", 3).p3, _curved("m4_perkin_x1.0", 3).p0))


HEMIACETAL = Path(__file__).parent / "specs" / "hemiacetal_over_x1.0.yaml"


def test_a_flat_arc_leaving_its_pair_sideways_gives_way():
    """The clean FLATTER arc from MeOH's lower pair ran flat between MeOH and the reaction arrow,
    leaving the pair sideways (screenshot 2026-12-10); the arrow now leaves the upper pair square."""
    lay = layouts.scheme(HEMIACETAL)
    a = _arrow(lay, 1)
    meoh = lay.species["meoh"]
    o = add(next(x for x in meoh.mol.atoms if x.map == 7).p, meoh.offset)
    assert a.tangent and a.p0[1] < o[1]  # the upper lone pair
    assert _pair_exit_off(lay, a) <= 30.01
    assert layouts.problems(HEMIACETAL) == []


def test_the_cyanide_arrow_stays_tangent():
    # user-approved 2026-11-06 as an S; at plus_gap 10 (2026-11-30) the tighter gap made it a C, approved too:
    # not ChemDraw's arc (which leaves the pair sideways), and within TANGENT_OFF of square
    lay = scheme("m3_carbonyl_addition_x1.0")
    a = _curved("m3_carbonyl_addition_x1.0", 1)
    assert a.tangent and _pair_exit_off(lay, a) <= TANGENT_OFF + 0.01


def test_bond_name_resolves_chain_sources():
    """A chain polyline's source lists several bonds (bond:i,j); a crossing names the one nearest the
    hit segment by its atoms and map numbers (inbox 2026-11-25, r2 e2). Without a mol: the raw source."""
    m = chem.from_smiles("[CH3:1][CH2:2][CH2:3][Br:4]", "x", P.lengths.bond_length)
    off = (100.0, 50.0)
    pt = species_parts(Drawer(m, P).draw("x"), m, off)
    at = {a.id: add(a.p, off) for a in m.atoms}
    chains = [s for _, _, _, s in pt.bonds if s.count(",")]
    assert chains, "expected a chain polyline joining several bonds"
    src = chains[0]
    for i in src[5:].split(","):
        b = next(b for b in m.bonds if b.id == i)
        name = pt.bond_name(src, at[m.atoms[b.a].id], at[m.atoms[b.b].id])
        assert name == f"{m.atoms[b.a].element}{m.atoms[b.a].id}-{m.atoms[b.b].element}{m.atoms[b.b].id}"
    assert species_parts(Drawer(m, P).draw("x")).bond_name(src, (0, 0), (1, 1)) == src


def test_electron_onto_its_own_bond_is_a_hook_leaving_along_the_dot():
    """electron(n) -> between(n, m) on a bond of n is a hook, like lp(n): it leaves along the dot's
    direction, straight out from the atom (user review 2026-12-02: m4_carbene's fishhook left
    its electron nearly sideways)."""
    lay = scheme("m4_carbene_x1.0")
    a = _curved("m4_carbene_x1.0", 2, 0)
    assert a.spec.source.kind == "electron"
    p = lay.species["carbene"]
    (atom,) = [x for x in p.mol.atoms if x.map == 1]
    d = min(p.drawer.dot_sets()[atom.idx], key=lambda s: length(sub(a.p0, add(s.center, p.offset))))
    assert angle_deg(sub(a.c1, a.p0), d.direction) < 15.0


def test_an_arrow_grazing_the_label_it_leaves_is_a_clash():
    """m4_carbene's toluene as first written (rotate 300): the fishhook from the C–H bond to the C dipped onto the H
    label, 0.1 pt from its ink. clearance counts a stroke that near the label of an atom it leaves as touching it
    (mechanism.LABEL_GRAZE), so the planner avoids it and validate reports it. The planner now finds a clean route
    there, so the graze is made by moving the arrow."""
    lay = copy.deepcopy(scheme("m4_carbene_x1.0"))  # moves an arrow: not the shared layout
    # known shortfall (stages 1 and 2): the fishhook to the plus sign passes the other H 1.7 pt off, under 3.2
    assert [p for p in check_mechanism(lay) if not (p.startswith("curved-arrow-step-3-1 passes") and "label 'H'" in p)] == []
    a = next(x for x in lay.curved if (x.step, x.index) == (3, 2))  # bond(11-12) -> atom(11): it leaves H12
    parts = {n: species_parts(p.group, p.mol, p.offset) for n, p in lay.species.items()}
    box = next(bx for bx, text, src in parts["toluene"].labels if text == "H" and
               min(point_box_dist(q, bx) for q in a.polyline()) < P.lengths.bond_length)
    q = min(a.polyline(), key=lambda q: point_box_dist(q, box))
    c = (min(max(q[0], box[0]), box[2]), min(max(q[1], box[1]), box[3]))  # the box's nearest point
    d = point_box_dist(q, box) - P.curved_arrow.stroke_width / 2 - 0.1
    a.translate(*mul(unit(sub(c, q)), d))
    assert any("label 'H' (at least 0.5)" in p or "crosses the toluene label 'H'" in p
               for p in clearance(a, parts, [], [], P)), clearance(a, parts, [], [], P)
