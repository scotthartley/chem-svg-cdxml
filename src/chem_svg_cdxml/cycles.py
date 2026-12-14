"""Interacting catalytic cycles (`cycles:` and `links:`; style-spec.md §15.4; release-1.1.md F2).

Each cycle is laid out as a single one (cycle.build_cycle), then turned and moved:

- Meshes: a mesh makes one step of each of two cycles one event. The meshes join the cycles in a
  tree (spec checks). The first cycle turns so that its meshed arc's middle faces the `arrange`
  side (row: 3 o'clock, column: 6 o'clock); each later cycle turns so that its meshed arc faces back
  at its partner, its center on the ray from the partner's center through the partner's arc, the
  circles `cycle.mesh_gap` apart there (more when the mesh label needs it: its extent along the
  ray plus `label_gap` each side). A cycle that would come within `clear` of one already placed
  (boxes, or a box and an arc) moves out along the ray until it doesn't. The mesh label sits
  centered in the gap.
- Connectors: a cubic arrow (bezier_arrow: the straight reaction head on its chord, as an arc
  arrow's) from the step leaving `from` to the step leaving `to`. It leaves the source arc along
  the outward normal (or up to 80° off it) and arrives at the target arc from outside, its tip on
  the arc. Joins: the source's in the second half of its arc (first at tail_join_out, the step's
  own leaving tails after it), the target's in the first half (first at tail_join_in). Of every
  join pair, angle pair (_ANGLES) and handle length (_HANDLES), the shortest curve that stays out
  of every circle and `label_clear` from every item, with its text or species `tail_text_gap`
  beyond its middle (on its outer side), wins; if none is clear the shortest is kept and reported
  (ConnectorLayout.clash; validate.py).

Groups: cycle-<name> per cycle (its own ids prefixed cycle-<name>-: cycle-<name>-arc-<n>, ...),
cycles-mesh-<i> (a mesh label), cycles-link-<i> (a connector: its path, then its text runs or its
species group), numbers.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path as FsPath

from . import richtext
from .arrows import head_marker
from .cycle import CycleLayout, drawers, move_box_beyond, samples, text_beyond, build_cycle, tail_items
from .geometry import Point, add, arc_point, box_gap, cubic_point, dot, mul, perp, point_box_dist, sub, union_box, unit
from .placed import Placed
from .preset import Preset, load_preset
from .row import axis_dy, plus
from .scene import Group, Path, TextRun
from .spec import CycleLink, NamedCycle, Spec

# connector curves tried: the angle of leaving (from the source circle's outward normal toward its
# travel) and of arriving (from the target's inward normal, toward its travel), and the handle
# lengths per chord
_ANGLES = tuple(math.radians(a) for a in (0, 30, 60, -30, 80))
_HANDLES = (0.3, 0.45, 0.6)


@dataclass
class MeshLayout:
    index: int  # 1-based, in links order
    link: CycleLink
    parent: str  # the cycle placed first
    child: str
    axis: Point  # unit, parent center -> child center
    gap: float  # between the circles at the facing arcs
    label: richtext.Line | None = None


@dataclass
class ConnectorLayout:
    index: int  # 1-based, in links order
    link: CycleLink
    source: str  # cycle names
    target: str
    curve: tuple[Point, Point, Point, Point]  # the cubic: tail, controls, tip (on the target's arc)
    path: Path
    group: Group
    line: richtext.Line | None = None
    plus: TextRun | None = None
    item: Placed | None = None
    clash: str | None = None


@dataclass
class CyclesLayout:
    root: Group
    preset: Preset
    cycles: dict[str, CycleLayout]
    meshes: list[MeshLayout] = field(default_factory=list)
    connectors: list[ConnectorLayout] = field(default_factory=list)

    @property
    def species(self) -> dict[str, Placed]:
        out = {n: p for c in self.cycles.values() for n, p in c.species.items()}
        out.update({c.link.species: c.item for c in self.connectors if c.item is not None})
        return out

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
    """Ink boxes of everything a cycle draws but its circle's arrows."""
    out = [p.group.ink_bbox() for n, p in lay.species.items() if n in lay.theta]
    out += [ln.ink() for ln in [*lay.labels.values(), *lay.numbers.values(), lay.center_text] if ln]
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


def build_cycles(spec: Spec, base_dir: FsPath, name: str = "cycles") -> CyclesLayout:
    preset = load_preset(spec.preset)
    c = preset.cycle
    placed = drawers(spec, base_dir, preset)
    by_name = {cy.name: cy for cy in spec.cycles}
    meshes = [(i, ln) for i, ln in enumerate(spec.links, 1) if ln.mesh is not None]
    conns = [(i, ln) for i, ln in enumerate(spec.links, 1) if ln.mesh is None]
    owner = {n: cy.name for cy in spec.cycles for n in cy.members}

    extra: dict[str, dict[int, list[int]]] = {cy.name: {} for cy in spec.cycles}
    for _, ln in conns:  # a connector is one more leaving tail on its source step, entering on its target's
        for n, side in ((ln.from_, 1), (ln.to, 0)):
            e = extra[owner[n]].setdefault(_step_index(by_name[owner[n]], n), [0, 0])
            e[side] += 1

    def build(cy: NamedCycle, face: tuple[int, float]) -> CycleLayout:
        return build_cycle(spec, base_dir, f"cycle-{cy.name}", cy, placed, f"cycle-{cy.name}", face,
                           {k: tuple(v) for k, v in extra[cy.name].items()}, number_group=False)

    # the mesh tree, from the first cycle
    first = spec.cycles[0]
    root_mesh = next(ln for _, ln in meshes if any(owner[n] == first.name for n in ln.mesh))
    mine = next(n for n in root_mesh.mesh if owner[n] == first.name)
    want = 0.0 if spec.arrange == "row" else -math.pi / 2
    lays: dict[str, CycleLayout] = {first.name: build(first, (_step_index(first, mine), want))}
    out = CyclesLayout(Group(name), preset, lays)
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
            label = None
            gap = c.mesh_gap
            if ln.label:
                label = richtext.layout_line(ln.label, 0.0, 0.0, preset.text.caption_size, preset, f"cycles-mesh:{i}")
                b = label.ink()
                gap = max(gap, abs(u[0]) * (b[2] - b[0]) + abs(u[1]) * (b[3] - b[1]) + 2 * c.label_gap)
            d = parent.radius + child.radius + gap
            child.translate(*add(parent.origin, mul(u, d)))
            for _ in range(400):  # move out along the ray until clear of every cycle placed so far
                if not any(_crowds(child, o, c.clear) for o in lays.values()):
                    break
                child.translate(*mul(u, 1.0))
                gap += 1.0
            lays[cname] = child
            if label is not None:
                b = label.ink()
                cx, cy = add(parent.origin, mul(u, parent.radius + gap / 2))
                label.shift(cx - (b[0] + b[2]) / 2, cy - (b[1] + b[3]) / 2)
            out.meshes.append(MeshLayout(i, ln, pname, cname, u, gap, label))
            queue.append(cname)

    for cy in spec.cycles:
        out.root.children.append(lays[cy.name].root)
    for m in sorted(out.meshes, key=lambda m: m.index):
        if m.label is not None:
            out.root.children.append(Group(f"cycles-mesh-{m.index}", m.label.runs))
    obstacles = [b for lay in lays.values() for b in _boxes(lay)] + [m.label.ink() for m in out.meshes if m.label]
    used = {k: {} for k in lays}  # cycle -> step -> [in, out] connector joins placed so far
    for i, ln in conns:
        con = _connector(spec, out, placed, i, ln, owner, by_name, used, obstacles)
        out.connectors.append(con)
        obstacles.append(con.group.ink_bbox())
        out.root.children.append(con.group)
    if out.numbers:
        out.root.children.append(Group("numbers", [Group(f"number-{n}", ln.runs) for n, ln in out.numbers.items()]))
    return out


def _joins(lay: CycleLayout, cy: NamedCycle, species: str, side: str, used: dict) -> list[Point]:
    """Where a connector may meet the step leaving `species`, best first. The default: the joins
    nearest the arc's middle (build_cycle's extra_tails moved the step's own tails out), a leaving
    one at tail_join_out, an entering one at tail_join_in, later connectors further out. Then the
    rest of that half of the arc (leaving: the second half, entering: the first), nearest first,
    half a `tail_room` apart along the arc."""
    c = lay.preset.cycle
    k = _step_index(cy, species)
    st = cy.ordered_steps()[k]
    a = lay.arcs[k]
    r = a.r + (lay.preset.equilibrium.shaft_spacing / 2 if a.kind != "forward" else 0.0)
    spacing = c.tail_room / (a.r * abs(a.a1 - a.a0))
    u = used.setdefault(k, [0, 0])
    if side == "out":
        frac = c.tail_join_out + spacing * u[1]
        lo, hi = 0.5, 0.92
        u[1] += 1
    else:
        frac = c.tail_join_in - spacing * u[0]
        lo, hi = 0.08, 0.5
        u[0] += 1
    frac = min(max(frac, 0.08), 0.92)
    n = max(0, int((hi - lo) / spacing * 2))  # half a tail_room apart
    fracs = [frac] + sorted((lo + (hi - lo) * j / n for j in range(n + 1) if n), key=lambda f: abs(f - frac))[1:] \
        if n else [frac]
    return [arc_point(a.center, r, a.a0 + f * (a.a1 - a.a0)) for f in fracs]


def _connector(spec: Spec, out: CyclesLayout, placed: dict[str, Placed], i: int, ln: CycleLink, owner: dict,
               by_name: dict, used: dict, obstacles: list) -> ConnectorLayout:
    preset, c = out.preset, out.preset.cycle
    src, dst = owner[ln.from_], owner[ln.to]
    A, B = out.cycles[src], out.cycles[dst]
    Ps = _joins(A, by_name[src], ln.from_, "out", used[src])
    Qs = _joins(B, by_name[dst], ln.to, "in", used[dst])
    gname = f"cycles-link-{i}"
    p = placed.get(ln.species) if ln.species else None
    extra: list[TextRun] = []
    run = line = None
    if p is not None and ln.text:  # the structure, "+" and the text, as a species tail
        b = p.group.ink_bbox()
        p.translate(-b[0], axis_dy(p, preset, bool(p.ring_centers)))
        run, right = plus(p.group.ink_bbox()[2] + preset.scheme.plus_gap, 0.0, preset, 1)
        line = richtext.layout_line(ln.text, 0.0, 0.0, preset.text.caption_size, preset, f"{gname}:text")
        ib = line.ink()
        line.shift(right + preset.scheme.plus_gap - ib[0], -preset.scheme.center_above_axis - (ib[1] + ib[3]) / 2)
        extra = [run] + line.runs

    def shift_item(dx: float, dy: float) -> None:
        p.translate(dx, dy)
        Group("", extra).translate(dx, dy)

    def item_box() -> tuple:
        return union_box([p.group.ink_bbox()] + [r.bbox() for r in extra])

    centers = [lay.center for lay in out.cycles.values()]
    hub = (sum(x for x, _ in centers) / len(centers), sum(y for _, y in centers) / len(centers))

    def build(cub: tuple, check: bool) -> ConnectorLayout:
        nonlocal line
        P, c1, c2, Q = cub
        path = bezier_arrow(P, c1, c2, Q, preset, gname, spec.arrow_head)
        m = cubic_point(P, c1, c2, Q, 0.5)
        off = sub(m, mul(add(P, Q), 0.5))
        if math.hypot(*off) < 1e-6:  # straight: away from the cycles
            off = sub(m, hub)
        direction = unit(off)
        if p is not None:
            move_box_beyond(shift_item, item_box(), m, direction, c.tail_text_gap)
            item, box = [p.group, *extra], item_box()
        else:
            line = richtext.layout_line(ln.text, 0.0, 0.0, preset.text.caption_size, preset, f"{gname}:text")
            text_beyond(line, m, direction, c.tail_text_gap)
            item, box = list(line.runs), line.ink()
        clash = _connector_clash(path, box, P, Q, obstacles, out, c) if check else None
        return ConnectorLayout(i, ln, src, dst, cub, path, Group(gname, [path, *item]), line, run, p, clash)

    # every join pair, leaving and arriving angle and handle length; the shortest clear curve wins
    cands = []
    for P in Ps:
        nA = unit(sub(P, A.center))
        tA = mul(perp(nA), -A.direction)
        for Q in Qs:
            nB = unit(sub(Q, B.center))
            tB = mul(perp(nB), -B.direction)
            d = math.dist(P, Q)
            for al in _ANGLES:
                dP = unit(add(mul(nA, math.cos(al)), mul(tA, math.sin(al))))
                for be in _ANGLES:
                    dQ = unit(add(mul(nB, -math.cos(be)), mul(tB, math.sin(be))))
                    for k in _HANDLES:
                        cub = (P, add(P, mul(dP, k * d)), sub(Q, mul(dQ, k * d)), Q)
                        pts = [cubic_point(*cub, j / 24) for j in range(25)]
                        cands.append((_curve_length(pts), cub, pts))
    cands.sort(key=lambda x: x[0])
    for _, cub, pts in cands:
        if _path_clash(pts, cub[0], cub[3], obstacles, out, c):
            continue
        con = build(cub, True)
        if con.clash is None:
            return con
    return build(cands[0][1], True)  # none clear: the shortest, reported


def _split(p0: Point, c1: Point, c2: Point, p3: Point, t: float) -> tuple[Point, Point, Point]:
    """The first piece of a cubic cut at t (de Casteljau): its controls and end."""
    def lerp(a, b):
        return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
    a, b, c = lerp(p0, c1), lerp(c1, c2), lerp(c2, p3)
    d, e = lerp(a, b), lerp(b, c)
    return a, d, lerp(d, e)


def bezier_arrow(p0: Point, c1: Point, c2: Point, p3: Point, preset: Preset, name: str,
                 variant: str | None = None) -> Path:
    """A forward arrow along the cubic p0 -> p3 (tip at p3): the shaft cut at the notch, head_inset
    from the tip, and the straight head turned onto the chord notch -> tip, as an arc arrow's
    (style-spec.md §15.1)."""
    inset = preset.head(variant).head_inset
    if math.dist(p0, p3) <= inset:
        raise ValueError(f"connector {name} is shorter than its head")
    lo, hi = 0.0, 1.0
    for _ in range(50):  # the last t with the curve inset from the tip
        m = (lo + hi) / 2
        lo, hi = (m, hi) if math.dist(cubic_point(p0, c1, c2, p3, m), p3) > inset else (lo, m)
    a, b, notch = _split(p0, c1, c2, p3, lo)
    t = unit(sub(notch, b)) if math.dist(notch, b) > 1e-9 else unit(sub(p3, notch))
    chord = unit(sub(p3, notch))
    turn = round(math.degrees(math.atan2(dot(chord, perp(t)), dot(chord, t))), 3)
    return Path((("M", p0), ("C", a, b, notch)), fill=False, stroke=preset.arrow.shaft_width, closed=False,
                source=name, marker_end=head_marker(preset, variant=variant, arc_turn=turn))


def _curve_length(pts: list[Point]) -> float:
    return sum(math.dist(a, b) for a, b in zip(pts, pts[1:]))


def _path_clash(samples: list[Point], P: Point, Q: Point, obstacles: list, out: CyclesLayout, c) -> str | None:
    pts = [q for q in samples if math.dist(q, P) > c.clear and math.dist(q, Q) > c.clear]
    for name, lay in out.cycles.items():
        # the cycles it joins: not inside the circle; others: label_clear outside it too
        own = any(abs(math.dist(e, lay.center) - lay.radius) < 2.0 for e in (P, Q))
        reach = lay.radius - 1.0 if own else lay.radius + c.label_clear
        if any(math.dist(q, lay.center) < reach for q in pts):
            return f"its path runs into cycle {name}"
    for b in obstacles:
        if any(point_box_dist(q, b) < c.label_clear for q in pts):
            return "its path runs too close to another item"
    return None


def _connector_clash(path: Path, box: tuple, P: Point, Q: Point, obstacles: list, out: CyclesLayout, c) -> str | None:
    """What a connector touches: its path (_path_clash), or its item within label_clear of an
    obstacle or of a cycle's arrows."""
    hit = _path_clash(samples(path, 16), P, Q, obstacles, out, c)
    if hit:
        return hit
    if any(math.dist(q, lay.center) < lay.radius + c.tail_text_gap for lay in out.cycles.values()
           for q in [(box[0], box[1]), (box[2], box[1]), (box[0], box[3]), (box[2], box[3])]):
        return "its text or structure is inside a cycle"
    if any(box_gap(box, b) < c.label_clear for b in obstacles):
        return "its text or structure is too close to another item"
    for lay in out.cycles.values():
        if any(point_box_dist(q, box) < c.label_clear for q in _arc_points(lay)):
            return "its text or structure is too close to a cycle's arrow"
    return None
