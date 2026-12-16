"""Interacting catalytic cycles (`cycles:` and `links:`; style-spec.md §15.4; release-1.1.md F2).

Each cycle is laid out as a single one (cycle.build_cycle), then turned and moved:

- Meshes: a mesh makes one step of each of two cycles one event. The meshes join the cycles in a
  tree (spec checks). The first cycle turns so that its meshed arc's middle faces the `arrange`
  side (row: 3 o'clock, column: 6 o'clock); each later cycle turns so that its meshed arc faces back
  at its partner, its center on the ray from the partner's center through the partner's arc, the
  circles `cycle.mesh_gap` apart there (0: the arcs touch; user decision 2026-12-14). While two
  cycles come within `clear` of each other (ink to ink, or ink to an arrow), every arrow of both
  grows (their `need`, so the radius too) and the whole layout is redone: the least growth that
  clears, by doubling from _BOOST_STEP and halving back; still crowded at _BOOST_MAX: reported
  (CyclesLayout.crowded; validate.py).
- A species made in one cycle and used in another is drawn twice, as a leaving tail of the one and
  an entering tail of the other (two species names, one SMILES; user decision 2026-12-14: no
  connector arrows between cycles).

A `cycle:` spec is a CyclesLayout too (single): its one cycle under the key "", so the figure,
the checks and the CDXML records have one path for both.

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
from .geometry import Point, add, arc_point, box_gap, mul, screen_dir_rad
from .ink import Ink, ink_of
from .placed import Placed
from .preset import Preset, load_preset
from .scene import Group
from .spec import CycleLink, NamedCycle, Spec

# meshed cycles that crowd each other: their arrows grow (pt) by doubling from _BOOST_STEP, up to
# _BOOST_MAX, then the least growth that clears is found to within _BOOST_STEP
_BOOST_STEP = 4.0
_BOOST_MAX = 128.0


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

    @classmethod
    def of(cls, cyc: CycleLayout) -> CyclesLayout:
        """A single cycle (a `cycle:` spec) as interacting cycles: it alone, under the key "", with
        no meshes; its root and group ids are its own (cycle-arc-<n>, ...)."""
        return cls(cyc.root, cyc.preset, {"": cyc})

    @property
    def single(self) -> CycleLayout | None:
        """The cycle of a `cycle:` spec (CyclesLayout.of), else None."""
        return self.cycles.get("")

    @property
    def species(self) -> dict[str, Placed]:
        return {n: p for c in self.cycles.values() for n, p in c.species.items()}

    @property
    def numbers(self) -> dict[str, richtext.Line]:
        return {n: ln for c in self.cycles.values() for n, ln in c.numbers.items()}


def _step_index(cyc: NamedCycle, name: str) -> int:
    """The 0-based step (from the cycle's start) that leaves species `name`."""
    return next(k for k, st in enumerate(cyc.ordered_steps()) if name in st.sources)


def _arc_mid(lay: CycleLayout, k: int) -> float:
    a = lay.arcs[k]
    return (a.a0 + a.a1) / 2


def _boxes(lay: CycleLayout) -> list[tuple]:
    """Ink boxes of what a cycle draws outside its circle: species, numbers, '+' signs, tails and
    branches (the step labels and center text sit inside it, where the other cycle can't meet them)."""
    out = [p.group.ink_bbox() for n, p in lay.species.items() if n in lay.theta]
    out += [ln.ink() for ln in lay.numbers.values()]
    out += [r.bbox() for r in lay.pluses]
    out += [t.group.ink_bbox() for t in lay.tails]
    out += [st.group.ink_bbox() for b in lay.branches for st in b.steps]
    out += [p.group.ink_bbox() for b in lay.branches for p in b.items]
    return out


def _arc_points(lay: CycleLayout, step: float = 2.0) -> list[Point]:
    """Points along a cycle's arrows, about `step` apart."""
    out = []
    for a in lay.arcs:
        n = max(2, int(a.r * abs(a.a1 - a.a0) / step))
        out += [arc_point(a.center, a.r, a.a0 + (a.a1 - a.a0) * j / n) for j in range(n + 1)]
    return out


def _crowds(a: CycleLayout, b: CycleLayout, clear: float) -> bool:
    """Does cycle a come within `clear` of cycle b (ink to ink, where their boxes are that close;
    or the ink of one to the other's arrows)?"""
    ba, bb = _boxes(a), _boxes(b)
    if any(box_gap(x, y) < clear for x in ba for y in bb) and _ink(a).gap(_ink(b)) < clear:
        return True
    pa, pb = _arc_points(a), _arc_points(b)  # an arrow to the other's ink (it may enter a box's empty corner)
    return bool((_ink(b).dists(pa) < clear).any() or (_ink(a).dists(pb) < clear).any())


def _ink(lay: CycleLayout) -> Ink:
    """The ink of what _boxes covers."""
    return ink_of([p.group for n, p in lay.species.items() if n in lay.theta]
                  + [r for ln in lay.numbers.values() for r in ln.runs] + lay.pluses + [t.group for t in lay.tails]
                  + [st.group for b in lay.branches for st in b.steps] + [p.group for b in lay.branches for p in b.items])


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
            u = screen_dir_rad(m)
            child.translate(*add(parent.origin, mul(u, parent.radius + child.radius + c.mesh_gap)))
            crowded += [(cname, o) for o, lay in lays.items() if _crowds(child, lay, c.clear)]
            lays[cname] = child
            out.meshes.append(MeshLayout(i, ln, pname, cname, u, c.mesh_gap))
            queue.append(cname)
    return out, crowded


def single(spec: Spec, base_dir: FsPath, name: str = "cycle") -> CyclesLayout:
    """A `cycle:` spec laid out (cycle.build_cycle) as a CyclesLayout (CyclesLayout.of)."""
    return CyclesLayout.of(build_cycle(spec, base_dir, name))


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
    grown: set[str] = set()  # the cycles whose arrows grow: both of each crowded pair

    def place(b: float):
        work = copy.deepcopy(placed)
        out, crowded = _place(spec, base_dir, name, preset, work, by_name, meshes, owner,
                              {cy.name: b if cy.name in grown else 0.0 for cy in spec.cycles}, first,
                              (_step_index(first, mine), want))
        grown.update(n for pair in crowded for n in pair)
        return out, crowded

    out, crowded = place(0.0)
    if crowded:  # longer arrows on both: their species move away from the touching arcs
        lo, hi = 0.0, _BOOST_STEP
        while True:  # doubling, until clear
            out, crowded = place(hi)
            if not crowded or hi >= _BOOST_MAX:
                break
            lo, hi = hi, min(2 * hi, _BOOST_MAX)
        if crowded:
            out.crowded = crowded
        else:  # then halving the bracket, down to _BOOST_STEP
            while hi - lo > _BOOST_STEP:
                mid = (lo + hi) / 2
                o, c = place(mid)
                lo, hi, out = (lo, mid, o) if not c else (mid, hi, out)
    for cy in spec.cycles:
        out.root.children.append(out.cycles[cy.name].root)
    if out.numbers:
        out.root.children.append(Group("numbers", [Group(f"number-{n}", ln.runs) for n, ln in out.numbers.items()]))
    return out

