"""Catalytic cycles (style-spec.md §15): the circle solver, arc arrows, tails and the spec."""

import math
from pathlib import Path

import pytest
from pydantic import ValidationError

from chem_svg_cdxml.arrows import arc_arrow, arc_equilibrium_arrow
from chem_svg_cdxml.cycle import TailLayout, _box_at, _join_clash, arc_ends, build_cycle, solve, tail_items
from chem_svg_cdxml.cycles import CyclesLayout
from chem_svg_cdxml.geometry_checks import check_cycles
from chem_svg_cdxml.ink import ink_of
from chem_svg_cdxml.geometry import arc_point, box_gap, length, point_box_dist, sub
from chem_svg_cdxml.figure import render_spec
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import TextRun
from chem_svg_cdxml.richtext import line_pitch, lines_box
from chem_svg_cdxml.spec import CycleTail, Spec, _names, load_spec


def check_cycle(lay):
    """geometry_checks.check_cycles of one cycle.build_cycle layout."""
    return check_cycles(CyclesLayout.of(lay))

ROOT = Path(__file__).resolve().parents[1]
TWO_STEP = ROOT / "examples" / "m6" / "m6_fueled_cycle_x1.0.yaml"  # two steps (inbox 2026-11-30)
EXAMPLES = sorted((ROOT / "examples" / "m6").glob("m6_*_cycle_x*.yaml"))
P = load_preset("acs1996")


def _cycle(steps, species=None, **kw):
    names = {s["from"] for s in steps} | {s["to"] for s in steps}
    sp = species or {n: {"smiles": "c1ccccc1"} for n in names}
    return Spec.model_validate({"species": sp, "cycle": {"steps": steps, **kw}})


def _ring(*names):
    return [{"from": a, "to": b} for a, b in zip(names, names[1:] + names[:1])]


@pytest.mark.parametrize("path", EXAMPLES, ids=lambda p: p.stem)
def test_examples_equal_free_arcs_start_on_top_and_clear(path):
    spec = load_spec(path)
    lay = build_cycle(spec, path.parent, path.stem)
    lengths = [lay.radius * abs(a.a1 - a.a0) for a in lay.arcs]
    assert max(lengths) - min(lengths) < 0.05
    assert lay.free == pytest.approx(lengths[0], abs=0.05)
    assert math.degrees(lay.theta[spec.cycle.members[0]]) == pytest.approx(spec.cycle.start_deg, abs=1e-6)
    c = P.cycle.clear
    inks = {n: ink_of([p.group]) for n, p in lay.species.items() if n in spec.cycle.members}
    for a in lay.arcs:  # no species' ink within `clear` of any arc (its own ends sit at `clear`: §15.2)
        qs = [arc_point(lay.center, lay.radius, a.a0 + (a.a1 - a.a0) * j / 100) for j in range(101)]
        for n, ink in inks.items():
            assert ink.dists(qs).min() > c - 0.1, (a.n, n)  # the solver's 0.05 pt rounds, 0.02 pt scan
        def at(pos: str, q) -> float:  # a position's ink hull: its species ("a + b"), numbers and '+' signs
            names = pos.split(" + ")
            items = [lay.species[n].group for n in names] + [r for n in names if n in lay.numbers for r in lay.numbers[n].runs]
            near = [r for r in lay.pluses if ink_of(items).hull().dist(((r.bbox()[0] + r.bbox()[2]) / 2, (r.bbox()[1] + r.bbox()[3]) / 2)) < 1]
            return ink_of(items + near).hull().dist(q)
        ends = [at(a.source, qs[0]), at(a.target, qs[-1])]
        assert c - 0.1 < min(ends) < c + 0.5, (a.n, ends)  # an end meets the ink at about `clear`
    assert not [t for t in lay.tails if t.clash]
    assert check_cycle(lay) == []


def test_example_groups():
    root = render_spec(ROOT / "examples" / "m6" / "m6_suzuki_cycle_x1.0.yaml")
    ids = {g.id for g in root.children}
    assert {"cycle-arc-1", "cycle-arc-2", "cycle-arc-3", "cycle-in-1-1", "cycle-in-2-1", "cycle-out-2-1",
            "cycle-out-3-1", "cycle-label-1", "cycle-center", "numbers", "species-pd0"} <= ids


def _radius(halves, need=40.0, labels=None):
    return solve(halves, need, P, -1.0, [_names(t) for t in labels] if labels else [[]] * len(halves))[0]


def test_radius_grows_with_count_and_size():
    small = [(10.0, 8.0)]
    rs = [_radius(small * n) for n in range(3, 9)]
    assert all(a < b for a, b in zip(rs, rs[1:]))
    assert _radius([(10.0, 8.0)] * 4) < _radius([(20.0, 8.0)] * 4) < _radius([(20.0, 16.0)] * 4)


def test_wide_species_takes_more_arc_at_the_top():
    """A wide box at 12 o'clock spans more of the circle than the same box at 3 o'clock would."""
    halves = [(40.0, 6.0), (6.0, 6.0), (6.0, 6.0), (6.0, 6.0)]
    R, (th, al, free) = solve(halves, 40.0, P, -1.0, [None] * 4)
    assert th[0] == pytest.approx(math.pi / 2)
    assert sum(al[0]) > 2 * sum(al[1])
    ends = arc_ends(th, al, -1.0)
    assert [R * abs(a1 - a0) for a0, a1 in ends] == pytest.approx([R * free] * 4, abs=0.01)


def test_labels_grow_the_radius_and_stay_clear():
    halves = [(12.0, 8.0)] * 3
    labels = ["oxidative addition", "transmetalation", "reductive elimination"]
    R0, R1 = _radius(halves), _radius(halves, labels=labels)
    assert R1 > R0
    R, (th, al, _) = solve(halves, 40.0, P, -1.0, [[t] for t in labels])
    from chem_svg_cdxml.cycle import _label_lines
    boxes = [lines_box(_label_lines([t], R, a0, a1, P, k)) for k, (t, (a0, a1)) in enumerate(zip(labels, arc_ends(th, al, -1.0)))]
    species = [_box_at(h, arc_point((0.0, 0.0), R, t)) for t, h in zip(th, halves)]
    assert all(box_gap(a, b) >= P.cycle.label_clear - 1e-6 for a in boxes for b in species)
    assert all(box_gap(boxes[i], boxes[j]) >= P.cycle.label_pair_clear - 1e-6 for i in range(3) for j in range(i + 1, 3))
    for b in boxes:  # every corner label_gap inside the circle
        assert max(math.hypot(x, y) for x in (b[0], b[2]) for y in (b[1], b[3])) <= R - P.cycle.label_gap + 1e-3


def test_label_lines_stack_centered_and_shrink_the_radius():
    """C4: a list label stacks its lines as a scheme's conditions (line_pitch, each centered on one
    x); the solver clears the stacked box, so two short lines need less radius than one long one."""
    from chem_svg_cdxml.cycle import _label_lines
    halves = [(12.0, 8.0)] * 3
    one = [["alkene coordination, migratory insertion"], ["transmetalation"], ["reductive elimination"]]
    two = [["alkene coordination", "migratory insertion"], ["transmetalation"], ["reductive", "elimination"]]
    R1 = solve(halves, 40.0, P, -1.0, one)[0]
    R, (th, al, _) = solve(halves, 40.0, P, -1.0, two)
    assert R < R1
    ends = arc_ends(th, al, -1.0)
    stacks = [_label_lines(t, R, a0, a1, P, k) for k, (t, (a0, a1)) in enumerate(zip(two, ends))]
    a, b = stacks[0]
    assert b.baseline - a.baseline == pytest.approx(line_pitch(a, b, P.text.caption_size, P))
    assert a.x0 + a.advance / 2 == pytest.approx(b.x0 + b.advance / 2)
    boxes = [lines_box(s) for s in stacks]
    species = [_box_at(h, arc_point((0.0, 0.0), R, t)) for t, h in zip(th, halves)]
    assert all(box_gap(x, y) >= P.cycle.label_clear - 1e-6 for x in boxes for y in species)
    for x in boxes:
        assert max(math.hypot(px, py) for px in (x[0], x[2]) for py in (x[1], x[3])) <= R - P.cycle.label_gap + 1e-3


def test_example_label_lines_drawn_in_one_group():
    path = ROOT / "examples" / "m6" / "m6_heck_precat_cycle_x1.0.yaml"
    lay = build_cycle(load_spec(path), path.parent, path.stem)
    assert [ln.text for ln in lay.labels[2]] == ["alkene coordination", "migratory insertion"]
    assert [len(v) for k, v in sorted(lay.labels.items()) if k != 2] == [1, 1, 1]
    before = [ln.baseline for ln in lay.labels[2]]
    lay.translate(3.0, 4.0)
    assert [ln.baseline for ln in lay.labels[2]] == pytest.approx([y + 4.0 for y in before])


def test_tail_text_does_not_change_the_radius(tmp_path):
    def radius(text):
        spec = _cycle([{"from": "a", "to": "b", "in": text}, {"from": "b", "to": "c"}, {"from": "c", "to": "a"}])
        return build_cycle(spec, tmp_path, "x").radius
    assert radius("X") == pytest.approx(radius("a much longer reagent, base, solvent"), abs=1e-6)


SUZUKI_R2 = """\
preset: acs1996
species:
  pd0:    {smiles: "CP(C)(C)->[Pd]<-P(C)(C)C", abbreviate: [PMe3]}
  oxadd:  {smiles: "Br[Pd@SP2](c1ccccc1)(<-P(C)(C)C)<-P(C)(C)C", abbreviate: [PMe3]}
  trans:  {smiles: "Cc1ccc(cc1)[Pd@SP1](c1ccccc1)(<-P(C)(C)C)<-P(C)(C)C", abbreviate: [PMe3]}
  phbr:   {smiles: "Brc1ccccc1"}
  boronic: {smiles: "Cc1ccc(cc1)B(O)O", abbreviate: ["B(OH)2"]}
  biaryl: {smiles: "Cc1ccc(cc1)-c1ccccc1"}
numbers: {pd0: I, oxadd: II, trans: III}
cycle:
  start: pd0
  direction: clockwise
  steps:
    - {from: pd0, to: oxadd, label: oxidative addition, in: {species: phbr}}
    - {from: oxadd, to: trans, label: transmetalation, in: [{species: boronic}, "base"], out: "BrB(OH)2"}
    - {from: trans, to: pd0, label: reductive elimination, out: {species: biaryl}}
"""


def test_crowded_joins_are_spaced_or_reported(tmp_path):
    """Inbox r2 suzuki_cycle: a retry put the "base" tail's join 8.3 pt from the leaving tail's,
    unreported. Joins on one step keep tail_join_clear apart, entering before leaving, or the
    tail is reported."""
    path = tmp_path / "suzuki_r2.yaml"
    path.write_text(SUZUKI_R2)
    lay = build_cycle(load_spec(path), tmp_path, "suzuki_r2")
    a = lay.arcs[1]
    tails = [t for t in lay.tails if t.n == 2]
    assert [t.side for t in tails] == ["in", "in", "out"]
    problems = check_cycle(lay)
    for i, t in enumerate(tails):
        for u in tails[:i]:
            fine = t.r_join * abs(t.join - u.join) >= P.cycle.tail_join_clear and \
                (u.side == t.side or (t.join - a.a0) / (a.a1 - a.a0) > (u.join - a.a0) / (a.a1 - a.a0))
            if not fine:
                assert t.clash and any(f"tail {t.index} " in m and t.clash in m for m in problems)


def test_join_clash_reasons():
    a0, a1, R, clear = math.radians(90), math.radians(-30), 100.0, P.cycle.tail_join_clear
    at = lambda f: a0 + f * (a1 - a0)  # noqa: E731
    leaving = TailLayout(2, "out", 1, at(0.6), R, 20.0, 80.0, (0.0, 0.0), None)
    near = at(0.6) - 8.0 / R * (1 if a1 > a0 else -1)  # 8 pt upstream
    assert _join_clash(near, "in", [leaving], a0, a1, R, clear) == "it joins the arc 8.0 pt from leaving tail 1"
    assert _join_clash(at(0.8), "in", [leaving], a0, a1, R, clear) == "it joins downstream of leaving tail 1"
    entering = TailLayout(2, "in", 1, at(0.4), R, 20.0, 80.0, (0.0, 0.0), None)
    assert _join_clash(at(0.2), "out", [entering], a0, a1, R, clear) == "it joins upstream of entering tail 1"
    assert _join_clash(at(0.4), "in", [leaving], a0, a1, R, clear) is None


def test_arc_arrow_tip_notch_and_marker():
    c, r = (5.0, 7.0), 30.0
    g = arc_arrow(c, r, math.radians(200), math.radians(320), P, "x", "standard")
    shaft = g.children[0]
    head = shaft.head_leaves()[0]
    tip = arc_point(c, r, math.radians(320))
    assert min(length(sub(q, tip)) for q in head.points) < 1e-3  # the turn is rounded to 0.001° (marker id)
    notch = shaft.points[-1]
    assert length(sub(notch, c)) == pytest.approx(r, abs=1e-9)
    assert length(sub(tip, notch)) == pytest.approx(P.head("standard").head_inset, abs=1e-9)
    assert "-arc" in shaft.marker_end.id
    with pytest.raises(ValueError, match="shorter than its head"):
        arc_arrow(c, r, 0.0, 0.1, P, "x")


@pytest.mark.parametrize("a1, outer", [(math.radians(100), False), (math.radians(-100), True)])
def test_arc_equilibrium_forward_shaft_left_of_travel(a1, outer):
    """Counter-clockwise travel (a1 > a0): the forward shaft is inside; clockwise: outside."""
    c, r = (0.0, 0.0), 40.0
    fwd, back = arc_equilibrium_arrow(c, r, 0.0, a1, P, "eq").children
    rf, rb = length(sub(fwd.points[0], c)), length(sub(back.points[0], c))
    assert (rf > rb) is outer
    assert abs(rf - rb) == pytest.approx(P.equilibrium.shaft_spacing, abs=1e-9)


def test_tail_items_merge_text_keep_species():
    tails = [CycleTail(text="PhCHO"), CycleTail(text="H+"), CycleTail(species="s"), CycleTail(text="base")]
    assert tail_items(tails) == [("PhCHO, H+", None), (None, "s"), ("base", None)]
    both = [CycleTail(species="s", text="N2"), CycleTail(text="base")]
    assert tail_items(both) == [("N2", "s"), ("base", None)]


def test_species_tail_with_text_draws_structure_plus_text():
    """{species: carbene, text: N2}: one leaving tail ending at the structure, "+" and N₂ to its
    right on the structure's axis (user review 2026-12-02: m6_sensitizer_cycle drew N₂ and the
    carbene on two arrows)."""
    path = Path(__file__).parents[1] / "examples" / "m6" / "m6_sensitizer_cycle_x1.0.yaml"
    lay = build_cycle(load_spec(path), path.parent)
    (t,) = [t for t in lay.tails if t.side == "out"]
    assert (t.species, t.text) == ("carbene", "N2")
    runs = [r for r in t.group.children if isinstance(r, TextRun)]
    plus = [r for r in runs if r.source.startswith("plus:")]
    text = [r for r in runs if not r.source.startswith("plus:")]
    assert len(plus) == 1 and "".join(r.text for r in text) == "N2"
    sb = lay.species["carbene"].group.ink_bbox()
    pb, tb = plus[0].bbox(), text[0].bbox()
    assert sb[2] < pb[0] < pb[2] < tb[0]
    assert plus[0] in lay.pluses
    assert (t.plus, t.line.runs, t.path, t.item) == (plus[0], text, t.group.children[0], lay.species["carbene"])
    assert check_cycle(lay) == []


def test_arc_and_tail_translate_their_records():
    """ArcLayout / TailLayout.translate move the group and every record with it (a cycle placed
    beside another)."""
    path = Path(__file__).parents[1] / "examples" / "m6" / "m6_sensitizer_cycle_x1.0.yaml"
    lay = build_cycle(load_spec(path), path.parent)
    d = (12.5, -7.25)
    for a in lay.arcs:
        b = a.group.ink_bbox()
        a.translate(*d)
        assert a.group.ink_bbox() == pytest.approx((b[0] + d[0], b[1] + d[1], b[2] + d[0], b[3] + d[1]))
        assert a.center == pytest.approx(d)
        assert arc_point(a.center, a.r, a.a1) == pytest.approx([v + w for v, w in zip(arc_point((0, 0), a.r, a.a1), d)])
    for t in lay.tails:
        b, end, off = t.group.ink_bbox(), t.free_end, t.item.offset if t.item else None
        o, b0, b1 = t.arc
        t.translate(*d)
        assert t.group.ink_bbox() == pytest.approx((b[0] + d[0], b[1] + d[1], b[2] + d[0], b[3] + d[1]))
        assert t.free_end == pytest.approx((end[0] + d[0], end[1] + d[1]))
        assert t.arc[0] == pytest.approx((o[0] + d[0], o[1] + d[1])) and t.arc[1:] == (b0, b1)
        if off is not None:
            assert t.item.offset == pytest.approx((off[0] + d[0], off[1] + d[1]))


def test_start_and_direction(tmp_path):
    spec = _cycle(_ring("a", "b", "c", "d"), start="c", direction="counterclockwise")
    assert spec.cycle.members == ["c", "d", "a", "b"]
    assert [s.from_ for s in spec.cycle.ordered_steps()] == ["c", "d", "a", "b"]
    lay = build_cycle(spec, tmp_path, "x")
    assert math.degrees(lay.theta["c"]) == pytest.approx(90.0)
    assert lay.theta["d"] > lay.theta["c"]  # counter-clockwise: the angles grow


@pytest.mark.parametrize("cycle, species, message", [
    ({"steps": [{"from": "a", "to": "b"}, {"from": "b", "to": "c"}, {"from": "c", "to": "b"}]}, None,
     "must be the `from` of the first step"),
    ({"steps": [{"from": "a", "to": "a"}]}, None, "at least 2"),
    ({"steps": _ring("a", "b", "c"), "start": "z"}, None, "start 'z' is not one of"),
    ({"steps": _ring("a", "b") + _ring("a", "c")}, None, "twice round the circle"),
    ({"steps": [{"from": "a", "to": "b", "in": {"species": "c"}}, {"from": "b", "to": "c"}, {"from": "c", "to": "a"}]},
     None, "on the circle"),
    ({"steps": _ring("a", "b", "c")}, {"a": {}, "b": {}, "c": {}, "d": {}}, "not used in the cycle: d"),
    ({"steps": [{"from": "a", "to": "b", "in": {}}, {"from": "b", "to": "c"},
                {"from": "c", "to": "a"}]}, None, "text, species, or both"),
    ({"steps": [{"from": "a", "to": "b", "label": []}, {"from": "b", "to": "c"}, {"from": "c", "to": "a"}]},
     None, "label: give at least one line"),
    ({"steps": [{"from": "a", "to": "b", "label": ["x", " "]}, {"from": "b", "to": "c"}, {"from": "c", "to": "a"}]},
     None, "label: line 2 is empty"),
])
def test_cycle_schema_errors(cycle, species, message):
    names = species or ({"a", "b", "c", "d"} if "'d'" in str(cycle) else {"a", "b", "c"})
    sp = {n: {"smiles": "C"} for n in names}
    with pytest.raises(ValidationError, match=message):
        Spec.model_validate({"species": sp, "cycle": cycle})


def test_two_step_cycle(tmp_path):
    """Inbox 2026-11-30: a two-step (fueled activation / deactivation) cycle was rejected by the
    schema. Its species sit at 12 and 6 o'clock and its two arcs run down either side. With a
    center text (the example has none), both labels sit level with it and keep label_pair_clear
    from it (4 pt read as one line)."""
    spec = load_spec(TWO_STEP)
    assert spec.cycle.members == ["acid", "anhydride"]
    lay = build_cycle(spec, TWO_STEP.parent, TWO_STEP.stem)
    # opposite, up to the two arcs' different reach into the boxes' empty corners (equal arrows)
    assert [math.degrees(lay.theta[n]) for n in ("acid", "anhydride")] == pytest.approx([90.0, -90.0], abs=6.0)
    assert len(lay.arcs) == 2 and [(a.source, a.target) for a in lay.arcs] == [("acid", "anhydride"), ("anhydride", "acid")]
    xs = [arc_point(lay.center, lay.radius, (a.a0 + a.a1) / 2)[0] for a in lay.arcs]
    assert xs[0] > 0 > xs[1]  # clockwise: down the right side, back up the left
    assert sorted(t.side for t in lay.tails) == ["in", "in", "out"] and not [t for t in lay.tails if t.clash]
    assert check_cycle(lay) == []
    spec.cycle.center = "fuel"
    lay = build_cycle(spec, TWO_STEP.parent, TWO_STEP.stem)
    center = lay.center_text.ink()
    assert all(box_gap(lines_box(lns), center) >= P.cycle.label_pair_clear - 1e-3 for lns in lay.labels.values())
    assert check_cycle(lay) == []


def test_cycle_and_steps_are_exclusive():
    with pytest.raises(ValidationError, match="either steps"):
        Spec.model_validate({"species": {n: {"smiles": "C"} for n in "abc"},
                             "steps": [{"from": "a", "to": "b"}], "cycle": {"steps": _ring("a", "b", "c")}})


# --------------------------------------------------------------------------- inbox 2026-12-01

PLUS = ROOT / "examples" / "m6" / "m6_anhydride_cycle_x1.0.yaml"  # two acids at 9 o'clock


@pytest.mark.parametrize("start_at, deg", [("top", 90.0), ("left", 180.0), ("bottom", 270.0), ("right", 0.0),
                                            (45, 45.0)])
def test_start_at(start_at, deg):
    """cycle.start_at puts the start species where asked (solve_thetas' θ0); the default is 12 o'clock."""
    spec = _cycle(_ring("a", "b", "c"), start_at=start_at)
    assert spec.cycle.start_deg == deg
    lay = build_cycle(spec, ROOT)
    assert math.degrees(lay.theta["a"]) % 360 == pytest.approx(deg % 360, abs=1e-6)
    lengths = [lay.radius * abs(a.a1 - a.a0) for a in lay.arcs]
    assert max(lengths) - min(lengths) < 0.05


def test_start_at_refused():
    with pytest.raises(ValidationError, match="start_at"):
        _cycle(_ring("a", "b"), start_at="left side")


def _plus_spec(start_at: str, **kw) -> Spec:
    sp = {"a1": {"smiles": "c1ccccc1C(=O)O"}, "a2": {"smiles": "CCC(=O)O"}, "b": {"smiles": "CCC(=O)OC(=O)c1ccccc1"}}
    steps = [{"from": ["a1", "a2"], "to": "b", "in": "EDC"}, {"from": "b", "to": ["a1", "a2"]}]
    return Spec.model_validate({"species": sp, "numbers": {"a1": 1, "a2": 2, "b": 3},
                                "cycle": {"steps": steps, "start_at": start_at, **kw}})


def test_position_schema():
    spec = _plus_spec("top", start="a2")
    assert spec.cycle.positions == [["a1", "a2"], ["b"]]
    assert spec.cycle.members == ["a1", "a2", "b"]
    sp = {n: {"smiles": "C"} for n in ("a1", "a2", "b")}
    with pytest.raises(ValidationError, match="must be the `from` of the first step"):
        Spec.model_validate({"species": sp, "cycle": {"steps": [{"from": ["a1", "a2"], "to": "b"},
                                                                 {"from": "b", "to": ["a2", "a1"]}]}})
    with pytest.raises(ValidationError, match="appears twice round the circle"):
        Spec.model_validate({"species": sp, "cycle": {"steps": [{"from": ["a1", "a2"], "to": ["b", "a1"]},
                                                                 {"from": ["b", "a1"], "to": ["a1", "a2"]}]}})
    with pytest.raises(ValidationError, match="at least one species"):
        Spec.model_validate({"species": sp, "cycle": {"steps": [{"from": [], "to": "b"}, {"from": "b", "to": []}]}})


def test_position_aligns_to_every_species_before_it():
    from chem_svg_cdxml.species import reference_for
    spec = _plus_spec("top")
    assert reference_for(spec, "b") == "a1|a2"
    assert reference_for(spec, "a1") is None and reference_for(spec, "a2") is None  # the start position


def _sp_ink(p):
    return p.group.ink_bbox()


def test_position_row_at_top():
    """At 12 or 6 o'clock a position is a scheme row: '+' plus_gap from each neighbour's ink, its
    ink center on the axis the species' centers (or rings) share, numbers on one baseline."""
    lay = build_cycle(_plus_spec("top"), ROOT)
    a1, a2 = lay.species["a1"], lay.species["a2"]
    assert lay.theta["a1"] == lay.theta["a2"] == pytest.approx(math.pi / 2)
    plus, = lay.pluses
    pb = plus.bbox()
    s = P.scheme
    assert pb[0] - _sp_ink(a1)[2] == pytest.approx(s.plus_gap, abs=1e-6)
    assert _sp_ink(a2)[0] - pb[2] == pytest.approx(s.plus_gap, abs=1e-6)
    tops = [lay.numbers[n].ink()[1] for n in ("a1", "a2")]
    assert tops[0] == pytest.approx(tops[1], abs=1e-6)
    assert check_cycle(lay) == []


def test_position_stacked_at_nine_oclock():
    """At 3 or 9 o'clock the species stack, ink centered on one vertical, each number under its own
    species and the '+' plus_gap below the number above and above the species below."""
    lay = build_cycle(_plus_spec("left"), ROOT)
    a1, a2 = lay.species["a1"], lay.species["a2"]
    assert lay.theta["a1"] == lay.theta["a2"] == pytest.approx(math.pi)
    c1, c2 = ((_sp_ink(a1)[0] + _sp_ink(a1)[2]) / 2), ((_sp_ink(a2)[0] + _sp_ink(a2)[2]) / 2)
    assert c1 == pytest.approx(c2, abs=1e-6)
    plus, = lay.pluses
    pb = plus.bbox()
    assert (pb[0] + pb[2]) / 2 == pytest.approx(c1, abs=1e-6)
    above = lay.numbers["a1"].ink()[3]
    assert pb[1] - above == pytest.approx(P.scheme.plus_gap, abs=1e-6)
    assert _sp_ink(a2)[1] - pb[3] == pytest.approx(P.scheme.plus_gap, abs=1e-6)
    assert check_cycle(lay) == []


@pytest.mark.parametrize("start_at, stack, column", [("left", "row", False), ("top", "column", True),
                                                     ("left", "auto", True), ("top", "auto", False)])
def test_stack_override(start_at, stack, column):
    """cycle.stack: row / column sets a list position's layout wherever it sits; auto judges by angle."""
    lay = build_cycle(_plus_spec(start_at, stack=stack), ROOT)
    a1, a2 = _sp_ink(lay.species["a1"]), _sp_ink(lay.species["a2"])
    if column:
        assert (a1[0] + a1[2]) / 2 == pytest.approx((a2[0] + a2[2]) / 2, abs=1e-6) and a2[1] > a1[3]
    else:
        assert a2[0] > a1[2]
    assert check_cycle(lay) == []


def test_stack_refused():
    with pytest.raises(ValidationError, match="stack"):
        _plus_spec("top", stack="diagonal")


def test_plus_example_groups():
    root = render_spec(PLUS)
    ids = {g.id for g in root.children}
    assert {"cycle-plus-1", "cycle-arc-1", "cycle-arc-2", "species-acid4", "species-acid3"} <= ids
