"""Off-cycle branches (`cycle.branches`; cycle._place_branch, style-spec.md §15.5, release-1.1.md F9).
The spec's refusals are tests/broken/cycle_branch_*.yaml and cycles_branch_mesh.yaml."""

import math
from functools import lru_cache
from pathlib import Path

import pytest
from layouts import example, problems
from lxml import etree

from chem_svg_cdxml.cycle import CycleLayout, build_cycle
from chem_svg_cdxml.cycles import build_cycles
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.ink import ink_of
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import load_spec

HECK = "m6_heck_precat_cycle_x1.0"
SPECS = Path(__file__).parent / "specs"
P = load_preset("acs1996")


@lru_cache(maxsize=None)
def heck() -> CycleLayout:
    path = example(HECK)
    return build_cycle(load_spec(path), path.parent, path.stem)


def test_example_validates():
    assert problems(example(HECK)) == []


def test_branches_enter_and_leave():
    lay = heck()
    entry, rest = lay.branches
    assert (entry.side, rest.side) == ("in", "out")
    assert [p.name for p in entry.items] == ["pdl2x2", "pdoac2"]  # from the circle outward
    assert [p.name for p in rest.items] == ["pdl3"]
    assert entry.clash is None and rest.clash is None


def test_entry_is_radial_and_rest_takes_its_angle():
    lay = heck()
    entry, rest = lay.branches
    assert entry.angle == pytest.approx(math.degrees(lay.theta["pd0"]) % 360 or 180.0, abs=1e-6)
    assert rest.angle == pytest.approx(150.0)
    for b in (entry, rest):
        u = (math.cos(math.radians(b.angle)), -math.sin(math.radians(b.angle)))
        for st in b.steps:  # straight along the ray, pointing in for an entry
            d = (st.head[0] - st.tail[0], st.head[1] - st.tail[1])
            L = math.hypot(*d)
            sign = -1.0 if b.side == "in" else 1.0
            assert (d[0] / L, d[1] / L) == pytest.approx((sign * u[0], sign * u[1]), abs=1e-9)


def test_arrow_ends_clear_of_the_ink_hulls():
    """Each arrow's ends sit cycle.clear from the ink hull before and after it along the ray."""
    lay = heck()
    c = P.cycle
    entry = lay.branches[0]
    hull = {n: ink_of([lay.species[n].group]).hull() for n in ("pd0", "pdl2x2", "pdoac2")}
    by_i = {st.i: st for st in entry.steps}
    # step 2: pdl2x2 -> pd0 (its head at pd0); step 1: pdoac2 -> pdl2x2
    assert hull["pd0"].dist(by_i[2].head) >= c.clear - 0.4  # pd0's box hull: numbers included (I below)
    assert hull["pdl2x2"].dist(by_i[2].tail) == pytest.approx(c.clear, abs=0.05)
    assert hull["pdl2x2"].dist(by_i[1].head) == pytest.approx(c.clear, abs=0.05)
    assert hull["pdoac2"].dist(by_i[1].tail) == pytest.approx(c.clear, abs=0.05)


def test_arrow_length_fits_conditions():
    lay = heck()
    by_i = {st.i: st for st in lay.branches[0].steps}
    for st in by_i.values():  # horizontal: the widest line, conditions_pad each side, the head's room
        width = max(ln.ink()[2] - ln.ink()[0] for ln in st.above + st.below)
        need = width + 2 * P.scheme.conditions_pad + P.head(None).head_inset
        assert math.dist(st.tail, st.head) == pytest.approx(max(P.scheme.arrow_min_length, need))
    rest = heck().branches[1].steps[0]  # at 150°: the text box's extent along the ray; two heads' room
    b = rest.above[0].ink()
    u = (math.cos(math.radians(150)), math.sin(math.radians(150)))
    need = abs(u[0]) * (b[2] - b[0]) + abs(u[1]) * (b[3] - b[1]) + 2 * P.scheme.conditions_pad + 2 * P.head(None).head_inset
    assert math.dist(rest.tail, rest.head) == pytest.approx(max(P.scheme.arrow_min_length, need))


def test_horizontal_conditions_above_and_below():
    """On a horizontal ray `above` is above the shaft and `below` under it, centered on tail -> notch."""
    st = {s.i: s for s in heck().branches[0].steps}[2]
    y = st.tail[1]
    assert st.above[0].ink()[3] < y and st.below[0].ink()[1] > y
    notch = st.head[0] - P.head(None).head_inset
    mid = (st.tail[0] + notch) / 2
    b = st.above[0].ink()
    assert (b[0] + b[2]) / 2 == pytest.approx(mid, abs=0.01)


def test_groups_and_cdxml_steps():
    lay = heck()
    ids = {g.id for g in lay.root.children}
    assert {"cycle-branch-1-1", "cycle-branch-1-2", "cycle-branch-2-1"} <= ids
    assert {f"species-{n}" for n in ("pdoac2", "pdl2x2", "pdl3")} <= ids
    root = etree.fromstring(spec_cdxml(example(HECK)).encode())
    steps = root.findall(".//scheme/step")
    assert len(steps) == 4 + 3
    lines = {g.get("id") for g in root.iter("graphic") if g.get("GraphicType") == "Line"}  # straight arrows
    straight = [s for s in steps if s.get("ReactionStepArrows") in lines]
    assert len(straight) == 3
    for s in straight:
        assert s.get("ReactionStepReactants") and s.get("ReactionStepProducts")


def test_translate_moves_branches():
    lay = heck()
    import copy
    moved = copy.deepcopy(lay)
    moved.translate(10.0, -5.0)
    for a, b in zip(lay.branches, moved.branches):
        for s, t in zip(a.steps, b.steps):
            assert t.tail == pytest.approx((s.tail[0] + 10.0, s.tail[1] - 5.0))
        for p, q in zip(a.items, b.items):
            pb, qb = p.group.ink_bbox(), q.group.ink_bbox()
            assert qb[0] == pytest.approx(pb[0] + 10.0)


def test_interacting_cycles_with_branches():
    path = SPECS / "cycles_branch_x1.0.yaml"
    assert problems(path) == []
    lay = build_cycles(load_spec(path), path.parent, path.stem)
    pd, cu = lay.cycles["pd"], lay.cycles["cu"]
    assert len(pd.branches) == 1 and len(cu.branches) == 1
    assert cu.branches[0].angle == pytest.approx(270.0)
    st = cu.branches[0].steps[0]  # straight down from the meshed species
    assert st.head[0] == pytest.approx(st.tail[0]) and st.head[1] > st.tail[1]
    # the precatalyst's arrow starts beside its own species, after the cycles were moved
    pre = pd.branches[0].steps[0]
    assert ink_of([pd.species["pre"].group]).hull().dist(pre.tail) == pytest.approx(P.cycle.clear, abs=0.05)


def test_crowded_branch_is_reported(tmp_path):
    """Two branches on one species, the second forced onto the first's line: reported, not hidden."""
    src = example(HECK).read_text().replace("    - angle: 150\n", "    - angle: 180\n")
    path = tmp_path / "crowded.yaml"
    path.write_text(src)
    assert any("branch 2" in p for p in problems(path))
