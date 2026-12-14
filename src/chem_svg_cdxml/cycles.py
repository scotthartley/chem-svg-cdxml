"""Interacting catalytic cycles (`cycles:` and `links:`; style-spec.md §15.4; release-1.1.md F2).

Each cycle is laid out as a single one (cycle.build_cycle), then turned and moved:

- Meshes: a mesh makes one step of each of two cycles one event. The meshes join the cycles in a
  tree (spec checks). The first cycle turns so that its meshed arc's middle faces the `arrange`
  side (row: 3 o'clock, column: 6 o'clock); each later cycle turns so that its meshed arc faces back
  at its partner, its center on the ray from the partner's center through the partner's arc, the
  circles `cycle.mesh_gap` apart there (0: the arcs touch; user decision 2026-12-14). While two
  cycles come within `clear` of each other (boxes, or a box and an arc), every arrow of both grows
  _BOOST_STEP (their `need`, so the radius too) and the whole layout is redone; still crowded after
  _BOOST_TRIES: reported (CyclesLayout.crowded; validate.py).
- A species made in one cycle and used in another is drawn twice, as a leaving tail of the one and
  an entering tail of the other (two species names, one SMILES; user decision 2026-12-14: no
  connector arrows between cycles).

Groups: cycle-<name> per cycle (its own ids prefixed cycle-<name>-: cycle-<name>-arc-<n>, ...),
numbers.
"""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field
from pathlib import Path as FsPath

from . import richtext
from .cycle import CycleLayout, build_cycle, drawers
from .geometry import Point, add, arc_point, box_gap, mul, point_box_dist
from .placed import Placed
from .preset import Preset, load_preset
from .scene import Group
from .spec import CycleLink, NamedCycle, Spec

# meshed cycles that crowd each other: their arrows grow this much (pt) per try, up to this many tries
_BOOST_STEP = 4.0
_BOOST_TRIES = 30


@dataclass
class MeshLayout:
    index: int  # 1-based, in links order
    link: CycleLink
    parent: str  # the cycle placed first
    child: str
    axis: Point  # unit, parent center -> child center
    gap: float  # between the circles at the facing arcs (mesh_gap)


@dataclass
class CyclesLayout:
    root: Group
    preset: Preset
    cycles: dict[str, CycleLayout]
    meshes: list[MeshLayout] = field(default_factory=list)
    crowded: list[tuple[str, str]] = field(default_factory=list)  # cycles still too close after the tries

    @property
    def species(self) -> dict[str, Placed]:
        return {n: p for c in self.cycles.values() for n, p in c.species.items()}

    @property
    def numbers(self) -> dict[str, richtext.Line]:
        return {n: ln for c in self.cycles.values() for n, ln in c.numbers.items()}


def _step_index(cyc: NamedCycle, name: str) -> int:
    """The 0-based step (from the cycle's start) that leaves species `name`."""
    return next(k for k, st in enumerate(cyc.ordered_steps()) if name in st.sources)


def _unit(a: float) -> Point:
    return (math.cos(a), -math.sin(a))


def _arc_mid(lay: CycleLayout, k: int) -> float:
    a = lay.arcs[k]
    return (a.a0 + a.a1) / 2


def _boxes(lay: CycleLayout) -> list[tuple]:
    """Ink boxes of what a cycle draws outside its circle: species, numbers, '+' signs and tails
    (the step labels and center text sit inside it, where the other cycle can't meet them)."""
    out = [p.group.ink_bbox() for n, p in lay.species.items() if n in lay.theta]
    out += [ln.ink() for ln in lay.numbers.values()]
    out += [r.bbox() for r in lay.pluses]
    out += [t.group.ink_bbox() for t in lay.tails]
    return out


def _arc_points(lay: CycleLayout, step: float = 2.0) -> list[Point]:
    """Points along a cycle's arrows, about `step` apart."""
    out = []
    for a in lay.arcs:
        n = max(2, int(a.r * abs(a.a1 - a.a0) / step))
        out += [arc_point(a.center, a.r, a.a0 + (a.a1 - a.a0) * j / n) for j in range(n + 1)]
    return out


def _crowds(a: CycleLayout, b: CycleLayout, clear: float) -> bool:
    """Does cycle a come within `clear` of cycle b (box to box, or a box to the other's arrows)?"""
    ba, bb = _boxes(a), _boxes(b)
    if any(box_gap(x, y) < clear for x in ba for y in bb):
        return True
    pa, pb = _arc_points(a), _arc_points(b)
    return any(point_box_dist(q, x) < clear for q in pa for x in bb) or \
        any(point_box_dist(q, x) < clear for q in pb for x in ba)


def _place(spec: Spec, base_dir: FsPath, name: str, preset: Preset, placed: dict, by_name: dict, meshes: list,
           owner: dict, boost: dict, first: NamedCycle, face: tuple) -> tuple[CyclesLayout, list]:
    """One pass of the mesh tree (module docstring): every cycle built and moved into place, the
    meshed circles `mesh_gap` apart; (the layout, the meshed pairs that crowd each other)."""
    c = preset.cycle

    def build(cy: NamedCycle, face: tuple[int, float]) -> CycleLayout:
        return build_cycle(spec, base_dir, f"cycle-{cy.name}", cy, placed, f"cycle-{cy.name}", face,
                           number_group=False, boost=boost[cy.name])

    lays: dict[str, CycleLayout] = {first.name: build(first, face)}
    out = CyclesLayout(Group(name), preset, lays)
    crowded = []
    queue = [first.name]
    while queue:
        pname = queue.pop(0)
        parent = lays[pname]
        for i, ln in meshes:
            ends = {owner[n]: n for n in ln.mesh}
            if pname not in ends:
                continue
            (cname, cstep), = [(o, n) for o, n in ends.items() if o != pname]
            if cname in lays:
                continue
            m = _arc_mid(parent, _step_index(by_name[pname], ends[pname]))
            child = build(by_name[cname], (_step_index(by_name[cname], cstep), m + math.pi))
            u = _unit(m)
            child.translate(*add(parent.origin, mul(u, parent.radius + child.radius + c.mesh_gap)))
            crowded += [(cname, o) for o, lay in lays.items() if _crowds(child, lay, c.clear)]
            lays[cname] = child
            out.meshes.append(MeshLayout(i, ln, pname, cname, u, c.mesh_gap))
            queue.append(cname)
    return out, crowded


def build_cycles(spec: Spec, base_dir: FsPath, name: str = "cycles") -> CyclesLayout:
    preset = load_preset(spec.preset)
    placed = drawers(spec, base_dir, preset)
    by_name = {cy.name: cy for cy in spec.cycles}
    meshes = list(enumerate(spec.links, 1))
    owner = {n: cy.name for cy in spec.cycles for n in cy.members}

    # the mesh tree, from the first cycle
    first = spec.cycles[0]
    root_mesh = next(ln for _, ln in meshes if any(owner[n] == first.name for n in ln.mesh))
    mine = next(n for n in root_mesh.mesh if owner[n] == first.name)
    want = 0.0 if spec.arrange == "row" else -math.pi / 2
    boost = {cy.name: 0.0 for cy in spec.cycles}
    for _ in range(_BOOST_TRIES):
        work = copy.deepcopy(placed)
        out, crowded = _place(spec, base_dir, name, preset, work, by_name, meshes, owner, boost, first,
                              (_step_index(first, mine), want))
        if not crowded:
            break
        for a, b in crowded:  # longer arrows on both: their species move away from the touching arcs
            boost[a] += _BOOST_STEP
            boost[b] += _BOOST_STEP
    else:
        out.crowded = crowded
    for cy in spec.cycles:
        out.root.children.append(out.cycles[cy.name].root)
    if out.numbers:
        out.root.children.append(Group("numbers", [Group(f"number-{n}", ln.runs) for n, ln in out.numbers.items()]))
    return out

