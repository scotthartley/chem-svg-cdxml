"""Interacting catalytic cycles (`cycles:` and `links:`; cycles.py, style-spec.md §15.4,
release-1.1.md F2). The spec's refusals are tests/broken/cycles_*.yaml."""

import math
from functools import lru_cache
from pathlib import Path

import pytest
from layouts import example, problems

from chem_svg_cdxml.cycles import CyclesLayout, build_cycles
from chem_svg_cdxml.spec import load_spec

EXAMPLES = ["m6_sonogashira_cycles_x1.0", "m6_photoredox_cycles_x1.0"]


@lru_cache(maxsize=None)
def built(stem: str, arrange: str | None = None) -> CyclesLayout:
    path = example(stem)
    spec = load_spec(path)
    if arrange is not None:
        spec = spec.model_copy(update={"arrange": arrange})
    return build_cycles(spec, path.parent, path.stem)


def meshed_arcs(out: CyclesLayout, m):
    """The parent's and the child's meshed arcs: the arcs whose middles face along the mesh axis."""
    def facing(lay, sign):
        def dot(a):
            mid = (a.a0 + a.a1) / 2
            return sign * (math.cos(mid) * m.axis[0] - math.sin(mid) * m.axis[1])
        return max(lay.arcs, key=dot), dot(max(lay.arcs, key=dot))
    return facing(out.cycles[m.parent], 1), facing(out.cycles[m.child], -1)


@pytest.mark.parametrize("stem", EXAMPLES)
def test_example_validates(stem):
    assert problems(example(stem)) == []


@pytest.mark.parametrize("stem", EXAMPLES)
def test_meshed_circles_touch(stem):
    """mesh_gap 0: the meshed arcs touch (user decision 2026-12-14); nothing left crowded."""
    out = built(stem)
    assert out.crowded == []
    assert len(out.meshes) == 1
    for m in out.meshes:
        a, b = out.cycles[m.parent], out.cycles[m.child]
        assert m.gap == out.preset.cycle.mesh_gap == 0
        assert math.dist(a.center, b.center) == pytest.approx(a.radius + b.radius + m.gap, abs=0.01)


@pytest.mark.parametrize("stem, steps", [
    ("m6_sonogashira_cycles_x1.0", {"pd": ("oxadd", "transm"), "cu": ("cuac", "cubr")}),
    ("m6_photoredox_cycles_x1.0", {"organo": ("aminorad", "iminium"), "photo": ("ru2x", "ru1")}),
])
def test_meshed_arcs_face_each_other(stem, steps):
    """Each meshed arc's middle lies on the line between the centers, facing the partner."""
    out = built(stem)
    for m in out.meshes:
        (pa, pdot), (ca, cdot) = meshed_arcs(out, m)
        assert pdot > 0.9999 and cdot > 0.9999
        assert (pa.source, pa.target) == steps[m.parent]
        assert (ca.source, ca.target) == steps[m.child]


@pytest.mark.parametrize("stem, opposite", [("m6_sonogashira_cycles_x1.0", True),
                                            ("m6_photoredox_cycles_x1.0", False)])
def test_turning_either_way(stem, opposite):
    """Meshed cycles may turn opposite ways (gears, Sonogashira) or the same way (photoredox)."""
    out = built(stem)
    a, b = (out.cycles[n] for n in (out.meshes[0].parent, out.meshes[0].child))
    assert (a.direction != b.direction) == opposite


@pytest.mark.parametrize("arrange, axis", [("row", (1.0, 0.0)), ("column", (0.0, 1.0))])
def test_arrange(arrange, axis):
    """The first cycle's meshed arc faces `arrange`: right (row) or down (column, y down)."""
    out = built("m6_sonogashira_cycles_x1.0", arrange)
    m = out.meshes[0]
    assert m.parent == "pd"
    assert m.axis[0] * axis[0] + m.axis[1] * axis[1] > 0.9999
    assert out.crowded == []


def test_group_ids_carry_the_cycle_name():
    """Each cycle's ids are prefixed cycle-<name>- (SVG ids unique across cycles)."""
    out = built("m6_sonogashira_cycles_x1.0")
    ids = [g.id for g in out.root.children]
    assert ids[:2] == ["cycle-pd", "cycle-cu"]
    for name in ("pd", "cu"):
        assert all(a.group.id.startswith(f"cycle-{name}-arc-") for a in out.cycles[name].arcs)


def test_radical_drawn_twice_as_tails():
    """The malonyl radical is made in the photocycle and used in the organocycle: two species names
    with one SMILES, a leaving tail of the one and an entering tail of the other."""
    spec = load_spec(example("m6_photoredox_cycles_x1.0"))
    out = built("m6_photoredox_cycles_x1.0")
    tails = {c: [t for t in lay.tails] for c, lay in out.cycles.items()}
    assert all(tails.values())
    smiles = {n: s.smiles for n, s in spec.species.items()}
    used_in = {c.name: set(c.tail_species) for c in spec.cycles}
    shared = {smiles[a] for a in used_in["organo"]} & {smiles[b] for b in used_in["photo"]}
    assert shared, "one SMILES on a tail of each cycle"


def test_meshed_start_at_refused():
    with pytest.raises(ValueError, match="start_at is set by the meshes"):
        load_spec(Path(__file__).parent / "broken" / "cycles_start_at.yaml")
