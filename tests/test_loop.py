"""The propagation loop (`species.<name>.loop`; loop.py, style-spec.md §15.6, release-1.1.md F10).
The spec's refusals are tests/broken/loop_*.yaml."""

import copy
import math
from pathlib import Path

import pytest
from layouts import example, problems, scheme
from lxml import etree

from chem_svg_cdxml.cycle import build_cycle
from chem_svg_cdxml.figure import build_figure, spec_cdxml
from chem_svg_cdxml.ink import ink_of
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import Circle, Group
from chem_svg_cdxml.spec import load_spec

RAFT = "m7_raft_main_x1.0"
SPECS = Path(__file__).parent / "specs"
P = load_preset("acs1996")


def structure(p) -> Group:
    """The species' drawing without its loop."""
    return Group("", [g for g in p.group.children if not (isinstance(g, Group) and g.id.startswith("loop-"))])


@pytest.mark.parametrize("path", [example(RAFT), SPECS / "loop_cycle_x1.0.yaml", SPECS / "loop_species_x1.0.yaml"],
                         ids=lambda p: p.stem)
def test_validates(path):
    assert problems(path) == []


def test_loops_drawn_on_the_radicals():
    lay = scheme(example(RAFT))
    looped = {n: p for n, p in lay.species.items() if p.loop is not None}
    assert sorted(looped) == ["pm", "pn"]
    for p in looped.values():
        lp = p.loop
        assert lp.r == P.loop.radius
        assert math.degrees(lp.a1 - lp.a0) == pytest.approx(-P.loop.sweep)  # clockwise on screen
        # over the radical's dot (top side), its circle `gap` + half a shaft from the structure's ink hull
        (dot,) = [leaf for g in p.group.children if isinstance(g, Group) and g.id.endswith("-radicals")
                  for leaf in g.leaves() if isinstance(leaf, Circle)]
        assert lp.center[0] == pytest.approx(dot.center[0])
        assert lp.center[1] < dot.center[1]
        hull = ink_of([structure(p)]).hull()
        assert hull.dist(lp.center) == pytest.approx(P.loop.gap + lp.r + P.arrow.shaft_width / 2, abs=0.05)
        # the opening faces the species: the gap's middle points straight down
        mid_gap = (lp.a0 + lp.a1) / 2 + math.pi
        assert math.cos(mid_gap) == pytest.approx(0.0, abs=1e-9) and math.sin(mid_gap) < 0


def monomer(lp) -> Group:
    (g,) = [c for c in lp.group.children if isinstance(c, Group) and c.id.endswith("-monomer")]
    return g


def test_text_and_monomer_beyond_the_loop():
    """k_p `text_gap` above the circle, the monomer's structure `text_gap` above k_p, centered on the loop."""
    lay = scheme(example(RAFT))
    lp = lay.species["pn"].loop
    texts = ["".join(r.text for r in ln.runs) for ln in lp.lines]
    assert texts == ["kp"]
    top, bottom = min(ln.ink()[1] for ln in lp.lines), max(ln.ink()[3] for ln in lp.lines)
    top_of_circle = lp.center[1] - lp.r - P.arrow.shaft_width / 2
    assert top_of_circle - bottom == pytest.approx(P.loop.text_gap, abs=0.01)
    b = monomer(lp).ink_bbox()
    assert top - b[3] == pytest.approx(P.loop.text_gap, abs=0.01)
    assert (b[0] + b[2]) / 2 == pytest.approx(lp.center[0])


def test_loop_joins_the_species_ink():
    """Row heights and boxes see the loop: the species' ink box reaches over it, its text and monomer."""
    lay = scheme(example(RAFT))
    p = lay.species["pn"]
    assert p.group.ink_bbox()[1] == pytest.approx(monomer(p.loop).ink_bbox()[1])


def test_structure_centered_on_the_row_not_the_loop():
    """Pn• lines up with the row as if it had no loop (row.anchor_y; user decision 2026-12-15)."""
    from chem_svg_cdxml.row import anchor_y
    lay = scheme(example(RAFT))
    for n in ("pn", "pm"):
        p = lay.species[n]
        b = structure(p).ink_bbox()
        assert anchor_y(p, False) == pytest.approx((b[1] + b[3]) / 2)
        assert p.group.ink_bbox()[1] < b[1]  # the loop and monomer rise above it


def test_translate_moves_the_loop():
    p = copy.deepcopy(scheme(example(RAFT)).species["pn"])
    q = copy.deepcopy(p.loop)
    c = p.loop.center
    p.translate(5.0, 7.0)
    assert p.loop.center == pytest.approx((c[0] + 5.0, c[1] + 7.0))
    arc = p.loop.group.children[0]
    assert arc.ink_bbox()[0] == pytest.approx(p.loop.center[0] - p.loop.r - P.arrow.shaft_width / 2, abs=0.6)
    assert p.loop.monomer[2] == pytest.approx((q.monomer[2][0] + 5.0, q.monomer[2][1] + 7.0))


def test_cycle_default_side_faces_away():
    path = SPECS / "loop_cycle_x1.0.yaml"
    lay = build_cycle(load_spec(path), path.parent, path.stem)
    p = lay.species["radical"]  # a tail species: top
    assert p.loop.center[1] < structure(p).ink_bbox()[1]


def test_species_side_and_direction():
    f = build_figure(SPECS / "loop_species_x1.0.yaml")
    (p,) = f.placed
    lp = p.loop
    assert math.degrees(lp.a1 - lp.a0) == pytest.approx(P.loop.sweep)  # counterclockwise
    assert lp.center[0] > ink_of([structure(p)]).hull().points()[0][0]
    b = structure(p).ink_bbox()
    assert lp.center[0] > b[2]  # right of the structure


@pytest.mark.parametrize("path", [example(RAFT), SPECS / "loop_cycle_x1.0.yaml", SPECS / "loop_species_x1.0.yaml"],
                         ids=lambda p: p.stem)
def test_cdxml_arc_and_caption(path):
    root = etree.fromstring(spec_cdxml(path).encode())
    spec = load_spec(path)
    n = sum(1 for sp in spec.species.values() if sp.loop is not None)
    arrows = [a for a in root.iter("arrow") if a.get("AngularSize") and abs(abs(float(a.get("AngularSize"))) - P.loop.sweep) < 0.1]
    assert len(arrows) == n
    texts = ["".join(s.text for s in t.iter("s")) for t in root.iter("t") if t.getparent().tag == "page"]
    for sp in spec.species.values():
        if sp.loop is not None:
            for line in sp.loop.lines:  # a caption per line, centered
                assert line.replace("*", "").replace("_", "") in texts
