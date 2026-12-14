"""Catalytic cycles (style-spec.md §15; design.md §10): species on a circle, arc arrows between
them, and tails for species entering and leaving.

ChemDraw has no cycle layout, so every rule here is ours (the presets' `cycle:` keys,
unmeasured; user decision 2026-10-29 on the geometry spike, since retired). Only the arc
arrows are measured (arrows.arc_arrow, §15.1).

- Circle: centered at (0, 0); angles in radians counter-clockwise on screen from +x. The start
  species sits at θ0, 90° (12 o'clock) unless `cycle.start_at` says otherwise, and a clockwise
  cycle runs the angles down.
- Species: each species' box (its ink, plus its compound number) is centered on the circle. The
  circle leaves the box `clear` (Euclidean) from its ink at θk ∓ αk, exactly (bisection). The θk
  make every free arc between neighbouring boxes the same length (a fixed-point loop from
  θ0), so a wide species takes more of the circle.
- A position with several species (a list in a step's from / to) is one box: a scheme row with
  '+' between (row.py: anchor_y, plus, plus_gap, numbers on one baseline) where it sits
  nearer 12 or 6 o'clock at the equal-box angles, else a column (_position).
- Radius: the smallest one where the free arc reaches the longest step's need
  (scheme.arrow_min_length, plus tail_room per tail on that step's busier side), the boxes keep
  `clear` from each other, and the step labels keep label_clear from the species and
  label_pair_clear from each other and from the center text (with two steps both labels sit
  level with it). A label sits on the inward line through its arc's middle, as far out as its
  ink stays label_gap inside the circle. Tails never change the radius.
- Arc arrows: each step's arrow fills its free arc (arrows.arc_step_arrow).
- Tails: an arc of tail_radius, tangent to the circle from outside at its join, turning
  tail_turn away from it: an entering tail upstream (drawn from its free end to the join), a
  leaving one downstream (an arc arrow, its head on the chord as §15.1). Consecutive text entries
  on one side share a tail ("PhCHO, H+"); each species gets its own. The last entering tail joins
  at tail_join_in of the arc and earlier ones tail_room (along the arc) further back; the first
  leaving one at tail_join_out and later ones further on. On an equilibrium step a tail joins
  the outer shaft. Its text or structure sits tail_text_gap beyond the free end, along the tail. A tail that
  would touch a species, a label or another tail's item, join the arc within tail_join_clear (along
  the arc) of another tail on its step, or put an entering join downstream of a leaving one, tries a
  larger radius, other turns and nearby joins (_TRIES), in that order; if none is clear it keeps the default and is reported
  (TailLayout.clash; validate.py).

Groups: species-<name>, numbers (number-<name>), cycle-arc-<n> (n from the start species round), cycle-plus-<i>,
cycle-in-<n>-<i> / cycle-out-<n>-<i> (the tail, then its text runs or its species group),
cycle-label-<n>, cycle-center.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path as FsPath

from . import richtext
from .arrows import arc_arrow, arc_step_arrow
from .geometry import Point, add, arc_point, arc_segments, box_gap, cubic_point, mul, point_box_dist, union_box
from .placed import Placed, number_line, place
from .preset import Preset, load_preset
from .row import axis_dy, center_under, number_baseline, plus
from .scene import Group, Path, TextRun
from .spec import Cycle, CycleStep, Spec
from .species import scheme_molecules

CENTER = (0.0, 0.0)
# a crowded tail's alternatives, tried in order after the default: radius factor, turn (deg) and
# join shift (fraction of the arc; positive away from the arc's middle, so away first)
_TRIES = [(f, t, dj) for f in (1.0, 1.3, 1.6) for t in (None, 65.0, 100.0, 50.0, 120.0)
          for dj in (0.0, 0.06, -0.06, 0.12, -0.12)]


@dataclass
class ArcLayout:
    n: int
    a0: float  # tail angle
    a1: float  # tip angle
    kind: str
    group: Group
    source: str
    target: str
    center: Point  # its circle's
    r: float

    def translate(self, dx: float, dy: float) -> None:
        self.group.translate(dx, dy)
        self.center = add(self.center, (dx, dy))


@dataclass
class TailLayout:
    n: int  # step
    side: str  # "in" | "out"
    index: int  # 1-based, in spec order
    join: float  # angle where it meets the circle of radius r_join
    r_join: float
    radius: float  # its own arc's radius
    turn: float  # degrees
    free_end: Point
    group: Group  # cycle-in-<n>-<i> / cycle-out-<n>-<i>: path, then the species' group, plus and line
    text: str | None = None
    species: str | None = None
    clash: str | None = None  # what it still touches (None: clear)
    arc: tuple[Point, float, float] | None = None  # its own circle's center and angles, as drawn (from, to)
    path: Path | None = None  # the tail itself (tail_path)
    line: richtext.Line | None = None  # its text (after the structure, for a species tail)
    plus: TextRun | None = None  # the '+' between a species tail's structure and its text
    item: Placed | None = None  # its species
    center: Point = CENTER  # the center of the circle it joins (join, r_join)

    def translate(self, dx: float, dy: float) -> None:
        """Move the tail, its species (group and records), plus and text, and its records."""
        Group("", [self.path, *([self.plus] if self.plus else []), *(self.line.runs if self.line else [])]).translate(dx, dy)
        if self.item is not None:
            self.item.translate(dx, dy)
        self.free_end, self.center = add(self.free_end, (dx, dy)), add(self.center, (dx, dy))
        if self.arc is not None:
            self.arc = (add(self.arc[0], (dx, dy)), *self.arc[1:])


@dataclass
class CycleLayout:
    root: Group
    preset: Preset
    radius: float
    direction: float  # +1 counter-clockwise on screen, -1 clockwise
    free: float  # free arc between neighbouring boxes, pt along the circle
    species: dict[str, Placed] = field(default_factory=dict)
    theta: dict[str, float] = field(default_factory=dict)
    arcs: list[ArcLayout] = field(default_factory=list)
    tails: list[TailLayout] = field(default_factory=list)
    labels: dict[int, richtext.Line] = field(default_factory=dict)  # step -> its label
    numbers: dict[str, richtext.Line] = field(default_factory=dict)
    center_text: richtext.Line | None = None
    pluses: list[TextRun] = field(default_factory=list)  # between the species of one position
    ids: str = "cycle"  # the prefix of its group ids (cycle-arc-<n>; `cycles:` cycle-<name>-arc-<n>)
    origin: Point = CENTER  # its circle's center (moved by translate)
    cycle: Cycle | None = None  # the spec's cycle it draws

    @property
    def center(self) -> Point:
        return self.origin

    def translate(self, dx: float, dy: float) -> None:
        """Move everything drawn and every record: species, arcs, tails, texts, '+' signs."""
        tail_pluses = [t.plus for t in self.tails if t.plus is not None]
        for n in self.theta:
            self.species[n].translate(dx, dy)
        for a in self.arcs:
            a.translate(dx, dy)
        for t in self.tails:
            t.translate(dx, dy)
        runs = [r for ln in [*self.labels.values(), *self.numbers.values(), self.center_text] if ln for r in ln.runs]
        runs += [r for r in self.pluses if not any(r is q for q in tail_pluses)]
        Group("", runs).translate(dx, dy)
        self.origin = add(self.origin, (dx, dy))


# --------------------------------------------------------------------------- solver


def _box_at(half: Point, p: Point):
    return (p[0] - half[0], p[1] - half[1], p[0] + half[0], p[1] + half[1])


def half_angles(R: float, theta: float, half: Point, clear: float) -> tuple[float, float] | None:
    """(α counter-clockwise, α clockwise): how far round the circle of radius R, each way from θ,
    a point first lies `clear` from the box of half-extents `half` centered at θ. None if it
    never does within a half turn (R too small for the box)."""
    box = _box_at(half, arc_point(CENTER, R, theta))
    out = []
    step = min(0.05, max(clear, 0.5) / R)
    for s in (1.0, -1.0):
        lo, d, hi = 0.0, step, None
        while d < math.pi:
            if point_box_dist(arc_point(CENTER, R, theta + s * d), box) >= clear:
                hi = d
                break
            lo, d = d, d + step
        if hi is None:
            return None
        for _ in range(40):
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if point_box_dist(arc_point(CENTER, R, theta + s * mid), box) >= clear else (mid, hi)
        out.append(hi)
    return out[0], out[1]


def _lead_trail(al: tuple[float, float], sign: float) -> tuple[float, float]:
    """(α toward the travel, α against it)."""
    return (al[0], al[1]) if sign > 0 else (al[1], al[0])


def solve_thetas(R: float, halves: list[Point], clear: float, sign: float, theta0: float = math.pi / 2):
    """(θk from θ0 (radians) with equal free arcs, (α ccw, α cw) per box, free angle per step),
    or None if a box swallows the circle or the boxes fill it."""
    n = len(halves)
    thetas = [theta0 + sign * 2 * math.pi * k / n for k in range(n)]
    new = thetas
    for _ in range(100):
        al = [half_angles(R, t, h, clear) for t, h in zip(thetas, halves)]
        if any(a is None for a in al):
            return None
        lt = [_lead_trail(a, sign) for a in al]
        free = 2 * math.pi - sum(a + b for a, b in lt)
        if free <= 0:
            return None
        new = [theta0]
        for k in range(1, n):
            new.append(new[-1] + sign * (lt[k - 1][0] + free / n + lt[k][1]))
        if max(abs(a - b) for a, b in zip(new, thetas)) < 1e-9:
            break
        thetas = new
    return new, al, free / n


def arc_ends(thetas: list[float], al: list, sign: float) -> list[tuple[float, float]]:
    """(tail angle, tip angle) of each step's free arc, step k from box k to box k + 1 (the last
    back to the first, unwrapped so the angles run the travel's way)."""
    n = len(thetas)
    out = []
    for k in range(n):
        nk = (k + 1) % n
        a0 = thetas[k] + sign * _lead_trail(al[k], sign)[0]
        a1 = thetas[nk] - sign * _lead_trail(al[nk], sign)[1] + (sign * 2 * math.pi if nk == 0 else 0.0)
        out.append((a0, a1))
    return out


def text_beyond(line: richtext.Line, anchor: Point, direction: Point, gap: float) -> None:
    """Move `line` so its ink box sits `gap` beyond `anchor` along the unit `direction`."""
    b = line.ink()
    move_box_beyond(lambda dx, dy: line.shift(dx, dy), b, anchor, direction, gap)


def move_box_beyond(shift, box, anchor: Point, direction: Point, gap: float) -> None:
    w, h = box[2] - box[0], box[3] - box[1]
    support = abs(direction[0]) * w / 2 + abs(direction[1]) * h / 2
    cx, cy = add(anchor, mul(direction, gap + support))
    shift(cx - (box[0] + box[2]) / 2, cy - (box[1] + box[3]) / 2)


def _label_line(text: str, R: float, a0: float, a1: float, preset: Preset, n: int, ids: str = "cycle") -> richtext.Line:
    """A step label inside the circle, on the inward line through the arc's middle: as far out
    as it goes with its ink at least label_gap inside the circle (every corner of its box)."""
    mid = (a0 + a1) / 2
    gap = preset.cycle.label_gap
    ln = richtext.layout_line(text, 0.0, 0.0, preset.text.caption_size, preset, f"{ids}-label:{n}")
    b = ln.ink()
    hw, hh = (b[2] - b[0]) / 2, (b[3] - b[1]) / 2
    u = (math.cos(mid), -math.sin(mid))  # outward

    def reach(d: float) -> float:  # farthest corner from the center, box center d out along u
        cx, cy = mul(u, d)
        return max(math.hypot(cx + sx * hw, cy + sy * hh) for sx in (-1, 1) for sy in (-1, 1))
    lo, hi = 0.0, R - gap
    if reach(lo) > R - gap:  # too big for the circle even at its center: centered (the radius grows)
        d = 0.0
    else:
        for _ in range(50):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if reach(m) <= R - gap else (lo, m)
        d = lo
    cx, cy = mul(u, d)
    ln.shift(cx - (b[0] + b[2]) / 2, cy - (b[1] + b[3]) / 2)
    return ln


def solve(halves: list[Point], need: float, preset: Preset, sign: float, labels: list[str | None],
          center_box=None, theta0: float = math.pi / 2):
    """The radius (module docstring) and its (θk, α per box, free angle)."""
    c = preset.cycle

    def ok(R: float) -> bool:
        s = solve_thetas(R, halves, c.clear, sign, theta0)
        if s is None or R * s[2] < need:
            return False
        boxes = [_box_at(h, arc_point(CENTER, R, t)) for t, h in zip(s[0], halves)]
        if any(box_gap(boxes[i], boxes[j]) < c.clear for i in range(len(boxes)) for j in range(i + 1, len(boxes))):
            return False
        lb = [_label_line(t, R, a0, a1, preset, k).ink() for k, (t, (a0, a1)) in
              enumerate(zip(labels, arc_ends(s[0], s[1], sign))) if t]
        texts = lb + ([center_box] if center_box else [])  # text beside text reads as one line
        return all(box_gap(a, b) >= c.label_clear for a in lb for b in boxes) and \
            all(box_gap(texts[i], texts[j]) >= c.label_pair_clear for i in range(len(texts)) for j in range(i + 1, len(texts)))

    lo, hi = 1.0, 40.0
    while not ok(hi):
        lo, hi = hi, hi * 1.5
        if hi > 1e5:
            raise ValueError("cycle: no radius fits these species")
    while hi - lo > 0.005:
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return hi, solve_thetas(hi, halves, c.clear, sign, theta0)


# --------------------------------------------------------------------------- tails


def tail_path(R: float, join: float, radius: float, turn_deg: float, sign: float, incoming: bool,
              preset: Preset, name: str, variant: str | None = None) -> tuple[Path, Point, Point, tuple]:
    """A tail on the circle of radius R at angle `join` (module docstring): its Path, its free
    end, the unit direction leaving the tail there (away from the join), and its arc as drawn
    (center, from angle, to angle: free end -> join entering, join -> free end leaving)."""
    J = arc_point(CENTER, R, join)
    o = add(J, mul((math.cos(join), -math.sin(join)), radius))  # the tail circle's center, outside
    beta = join + math.pi  # J seen from o
    # going the travel's way at J, the tail circle runs the other way round
    turn = math.radians(turn_deg) * (1.0 if incoming else -1.0) * sign
    end = beta + turn
    F = arc_point(o, radius, end)
    d = 1.0 if end > beta else -1.0
    away = (-math.sin(end) * d, -math.cos(end) * d)
    w = preset.arrow.shaft_width
    if incoming:
        return (Path(arc_segments(o, radius, end, beta), fill=False, stroke=w, closed=False, source=name), F, away,
                (o, end, beta))
    # the head on its chord (§15.1)
    return arc_arrow(o, radius, beta, end, preset, name, variant).children[0], F, away, (o, beta, end)


def samples(path: Path, n: int = 8) -> list[Point]:
    out, cur = [], None
    for seg in path.segments:
        if seg[0] == "C":
            out += [cubic_point(cur, *seg[1:], k / n) for k in range(1, n + 1)]
        else:
            out.append(seg[1])
        cur = seg[-1]
    return out + [h for leaf in path.head_leaves() for h in leaf.points]


# --------------------------------------------------------------------------- build


def drawers(spec: Spec, base_dir: FsPath, preset: Preset) -> dict[str, Placed]:
    return {n: place(n, mol, preset, spec.species[n].show_lone_pairs)
            for n, mol in scheme_molecules(spec, base_dir).items()}


def _number(spec: Spec, p: Placed, preset: Preset) -> richtext.Line | None:
    """The species' bold compound number, ink-centered under its ink, number_gap below."""
    if p.name not in (spec.numbers or {}):
        return None
    ln = number_line(spec, p.name, preset)
    b = p.group.ink_bbox()
    center_under(ln, b, number_baseline(b[3], [ln], preset))
    return ln


def _runs(ln: richtext.Line | None) -> list[TextRun]:
    return ln.runs if ln is not None else []


def _stacked(theta: float) -> bool:
    """A position nearer 3 or 9 o'clock than 12 or 6 stacks its species (a column); others make a row."""
    return abs(math.cos(theta)) > abs(math.sin(theta)) + 1e-9


def _position(spec: Spec, names: list[str], placed: dict[str, Placed], numbers: dict[str, richtext.Line | None],
              preset: Preset, stacked: bool, first_plus: int) -> tuple[list[TextRun], tuple]:
    """Lay out one position's species (more than one) with '+' between, in their own frame: a row
    as in a scheme (centers or rings on one axis, plus_gap to each '+', numbers on one baseline),
    or a column (ink centered on x = 0, each number under its species, plus_gap above and below
    each '+'). Fills `numbers`; returns the '+' runs and the box of it all."""
    s = preset.scheme
    pluses = []
    if not stacked:
        use_rings = all(placed[n].ring_centers for n in names)
        x = 0.0
        for i, n in enumerate(names):
            p = placed[n]
            b = p.group.ink_bbox()
            p.translate(x - b[0], axis_dy(p, preset, use_rings))
            x += b[2] - b[0]
            if i < len(names) - 1:
                run, right = plus(x + s.plus_gap, 0.0, preset, first_plus + len(pluses))
                pluses.append(run)
                x = right + s.plus_gap
        low = max(placed[n].group.ink_bbox()[3] for n in names)
        for n in names:
            numbers[n] = _number(spec, placed[n], preset)
            Group("", _runs(numbers[n])).translate(0.0, low - placed[n].group.ink_bbox()[3])
    else:
        y = 0.0
        for i, n in enumerate(names):
            p = placed[n]
            numbers[n] = _number(spec, p, preset)
            b = union_box([p.group.ink_bbox()] + [r.bbox() for r in _runs(numbers[n])])
            dx, dy = -(b[0] + b[2]) / 2, y - b[1]
            p.translate(dx, dy)
            Group("", _runs(numbers[n])).translate(dx, dy)
            y += b[3] - b[1]
            if i < len(names) - 1:
                run, _ = plus(0.0, 0.0, preset, first_plus + len(pluses))
                pb = run.bbox()  # a run's bbox is its ink
                Group("", [run]).translate(-(pb[0] + pb[2]) / 2, y + s.plus_gap - pb[1])
                pluses.append(run)
                y += s.plus_gap + (pb[3] - pb[1]) + s.plus_gap
    boxes = [placed[n].group.ink_bbox() for n in names] + [r.bbox() for n in names for r in _runs(numbers[n])]
    boxes += [r.bbox() for r in pluses]
    return pluses, union_box(boxes)


def build_cycle(spec: Spec, base_dir: FsPath, name: str = "cycle", cyc: Cycle | None = None,
                placed: dict[str, Placed] | None = None, ids: str = "cycle", face: tuple[int, float] | None = None,
                extra_tails: dict[int, tuple[int, int]] | None = None, number_group: bool = True,
                boost: float = 0.0) -> CycleLayout:
    """Lay out `cyc` (the spec's cycle by default) centered on (0, 0). `placed`: drawers to use
    (shared by several cycles); `ids`: the group-id prefix; `face` (k, angle): turn the cycle so
    the middle of step k's arc (0-based from the start) sits at `angle` (radians), in place of
    `start_at`; `extra_tails` {k: (in, out)}: joins on step k that aren't its own tails
    (connectors), counted in the step's need and given the joins nearest the arc's middle (its
    own tails move out); `number_group`: add the `numbers` group; `boost`: pt added to every
    step's need (interacting cycles lengthen the arrows until meshed cycles clear each other)."""
    cyc = cyc or spec.cycle
    preset = load_preset(spec.preset)
    c = preset.cycle
    sign = -1.0 if cyc.direction == "clockwise" else 1.0
    placed = placed if placed is not None else drawers(spec, base_dir, preset)
    positions = cyc.positions
    steps: list[CycleStep] = cyc.ordered_steps()
    theta0 = math.radians(cyc.start_deg)
    extra_tails = extra_tails or {}

    numbers: dict[str, richtext.Line | None] = {}
    pluses: dict[int, list[TextRun]] = {}
    halves = []
    for k, names in enumerate(positions):  # each position's box (ink, numbers, '+') centered on the origin
        if len(names) == 1:
            p = placed[names[0]]
            numbers[names[0]] = _number(spec, p, preset)
            runs, b = [], union_box([p.group.ink_bbox()] + [r.bbox() for r in _runs(numbers[names[0]])])
        else:  # cycle.stack, or (auto) by where the position would sit with equal boxes
            stacked = (cyc.stack == "column" if cyc.stack != "auto"
                       else _stacked(theta0 + sign * 2 * math.pi * k / len(positions)))
            runs, b = _position(spec, names, placed, numbers, preset, stacked,
                                1 + sum(len(r) for r in pluses.values()))
        pluses[k] = runs
        dx, dy = -(b[0] + b[2]) / 2, -(b[1] + b[3]) / 2
        for n in names:
            placed[n].translate(dx, dy)
            Group("", _runs(numbers[n])).translate(dx, dy)
        Group("", runs).translate(dx, dy)
        halves.append(((b[2] - b[0]) / 2, (b[3] - b[1]) / 2))

    center_line = None
    if cyc.center:
        center_line = richtext.layout_line(cyc.center, 0.0, 0.0, preset.text.caption_size, preset, f"{ids}-center")
        b = center_line.ink()
        center_line.shift(-(b[0] + b[2]) / 2, -(b[1] + b[3]) / 2)

    need = max(preset.scheme.arrow_min_length + c.tail_room * max(len(tail_items(st.in_)) + extra_tails.get(k, (0, 0))[0],
                                                                  len(tail_items(st.out)) + extra_tails.get(k, (0, 0))[1])
               for k, st in enumerate(steps)) + boost
    labels, center_box = [st.label for st in steps], center_line.ink() if center_line else None
    R, (thetas, al, free) = solve(halves, need, preset, sign, labels, center_box, theta0)
    if face is not None:  # turn until step k's arc is centered on the angle (boxes are upright, so iterate)
        k, want = face
        for _ in range(12):
            a0, a1 = arc_ends(thetas, al, sign)[k]
            d = (want - (a0 + a1) / 2 + math.pi) % (2 * math.pi) - math.pi
            if abs(d) < 1e-5:
                break
            theta0 += d
            R, (thetas, al, free) = solve(halves, need, preset, sign, labels, center_box, theta0)
    out = CycleLayout(Group(name), preset, R, sign, R * free, ids=ids, cycle=cyc)
    boxes = []
    for k, (names, t) in enumerate(zip(positions, thetas)):
        x, y = arc_point(CENTER, R, t)
        for n in names:
            p = placed[n]
            p.translate(x, y)
            Group("", _runs(numbers[n])).translate(x, y)
            out.species[n], out.theta[n] = p, t
            out.root.children.append(p.group)
        for run in pluses[k]:
            Group("", [run]).translate(x, y)
            out.pluses.append(run)
            out.root.children.append(Group(f"{ids}-plus-{len(out.pluses)}", [run]))
        boxes.append(union_box([placed[n].group.ink_bbox() for n in names] + [r.bbox() for n in names for r in _runs(numbers[n])]
                               + [r.bbox() for r in pluses[k]]))

    ends = arc_ends(thetas, al, sign)
    label_boxes = []
    for k, (st, (a0, a1)) in enumerate(zip(steps, ends), 1):
        g = arc_step_arrow(st.arrow_type, CENTER, R, a0, a1, preset, f"{ids}-arc-{k}", spec.arrow_head)
        out.arcs.append(ArcLayout(k, a0, a1, st.arrow_type, g, " + ".join(st.sources), " + ".join(st.targets), CENTER, R))
        out.root.children.append(g)
        if st.label:
            ln = _label_line(st.label, R, a0, a1, preset, k, ids)
            out.labels[k] = ln
            label_boxes.append(ln.ink())
            out.root.children.append(Group(f"{ids}-label-{k}", ln.runs))
    if center_line:
        out.center_text = center_line
        out.root.children.append(Group(f"{ids}-center", center_line.runs))
        label_boxes.append(center_line.ink())

    obstacles = boxes + label_boxes
    for k, (st, (a0, a1)) in enumerate(zip(steps, ends), 1):
        r_join = R + (preset.equilibrium.shaft_spacing / 2 if st.arrow_type != "forward" else 0.0)
        spacing = c.tail_room / (R * abs(a1 - a0))  # fraction of the arc between tails on one side
        for side, tails in (("in", st.in_), ("out", st.out)):
            items = tail_items(tails)
            for i, (text, species) in enumerate(items):
                ex = extra_tails.get(k - 1, (0, 0))  # connectors take the joins nearest the arc's middle
                frac = (c.tail_join_in - spacing * (len(items) - 1 - i + ex[0]) if side == "in"
                        else c.tail_join_out + spacing * (i + ex[1]))
                lay = _place_tail(spec, out, placed, k, side, i + 1, text, species, a0, a1, frac, r_join, obstacles)
                obstacles.append(lay.group.ink_bbox())
                out.tails.append(lay)
                out.root.children.append(lay.group)

    if any(numbers.values()):
        out.numbers = {n: ln for n, ln in numbers.items() if ln is not None}
    if out.numbers and number_group:
        out.root.children.append(Group("numbers", [Group(f"number-{n}", ln.runs) for n, ln in out.numbers.items()]))
    return out


def tail_items(tails) -> list[tuple[str | None, str | None]]:
    """(text, species) per tail drawn on one side of a step: consecutive text entries share one
    tail, joined by ", " (reagents written together); each species gets its own, with its text
    when it has one (structure + text)."""
    out: list[list] = []
    for t in tails:
        if t.text is not None and t.species is None and out and out[-1][0] is not None and out[-1][1] is None:
            out[-1][0] += ", " + t.text
        else:
            out.append([t.text, t.species])
    return [tuple(x) for x in out]


def _place_tail(spec: Spec, out: CycleLayout, placed: dict[str, Placed], k: int, side: str, i: int,
                text: str | None, species: str | None, a0: float, a1: float, frac: float, r_join: float,
                obstacles: list) -> TailLayout:
    """One tail, with the first of _TRIES whose path and item stay clear (module docstring)."""
    preset, c, sign = out.preset, out.preset.cycle, out.direction
    incoming = side == "in"
    name = f"{out.ids}-{side}-{k}-{i}"
    away_mid = -1.0 if incoming else 1.0  # entering joins sit before the middle, leaving ones after
    p = placed.get(species) if species else None
    siblings = [t for t in out.tails if t.n == k]  # placed in -> out, in spec order
    extra: list[TextRun] = []  # a species tail with text: "+" and the text after the structure, as in a scheme row
    run = ln = None
    if p is not None and text:
        b = p.group.ink_bbox()
        p.translate(-b[0], axis_dy(p, preset, bool(p.ring_centers)))
        run, right = plus(p.group.ink_bbox()[2] + preset.scheme.plus_gap, 0.0, preset, len(out.pluses) + 1)
        ln = richtext.layout_line(text, 0.0, 0.0, preset.text.caption_size, preset, f"{out.ids}-{side}:{k}")
        ib = ln.ink()
        ln.shift(right + preset.scheme.plus_gap - ib[0], -preset.scheme.center_above_axis - (ib[1] + ib[3]) / 2)
        extra = [run] + ln.runs

    def shift_item(dx: float, dy: float) -> None:
        p.translate(dx, dy)
        Group("", extra).translate(dx, dy)

    def item_box() -> tuple:
        return union_box([p.group.ink_bbox()] + [r.bbox() for r in extra])
    first = None
    for f, turn, dj in _TRIES:
        radius, turn = c.tail_radius * f, turn if turn is not None else c.tail_turn
        fr = min(max(frac + away_mid * dj, 0.05), 0.95)
        join = a0 + fr * (a1 - a0)
        path, F, away, arc = tail_path(r_join, join, radius, turn, sign, incoming, preset, name, spec.arrow_head)
        if p is not None:
            move_box_beyond(shift_item, item_box(), F, away, c.tail_text_gap)
            item, box = p.group, item_box()
        else:
            ln = richtext.layout_line(text, 0.0, 0.0, preset.text.caption_size, preset, f"{out.ids}-{side}:{k}")
            text_beyond(ln, F, away, c.tail_text_gap)
            item, box = ln.runs, ln.ink()
        clash = _tail_clash(path, box, obstacles, out, c.label_clear) or \
            _join_clash(join, side, siblings, a0, a1, r_join, c.tail_join_clear)
        lay = TailLayout(k, side, i, join, r_join, radius, turn, F,
                         Group(name, [path] + ([item, *extra] if p is not None else item)), text, species, clash, arc,
                         path, ln, run, p)
        if first is None:
            first = lay
        if clash is None:
            break
    else:
        lay = first
        if p is not None:  # the species was moved by the later tries: put it back at the default
            _, F, away, _ = tail_path(r_join, lay.join, lay.radius, lay.turn, sign, incoming, preset, name, spec.arrow_head)
            move_box_beyond(shift_item, item_box(), F, away, c.tail_text_gap)
            lay.group.children = [lay.path, p.group, *extra]
    if p is not None:
        out.species[species] = p
    out.pluses += extra[:1]  # the CDXML writes it with the position pluses
    return lay


def _tail_clash(path: Path, item_box, obstacles: list, out: CycleLayout, clear: float) -> str | None:
    """What the tail touches: its path within `clear` of an obstacle box (species, labels, the
    center text, earlier tails), or its item within `clear` of one or of the circle's arrows."""
    pts = samples(path)
    for b in obstacles:
        if box_gap(item_box, b) < clear:
            return "its text or structure is too close to another item"
        if min(point_box_dist(q, b) for q in pts) < clear:
            return "its path runs too close to another item"
    for a in out.arcs:  # the circle's arrows, sampled about every 2 pt
        n = max(2, int(out.radius * abs(a.a1 - a.a0) / 2))
        if any(point_box_dist(arc_point(CENTER, out.radius, a.a0 + (a.a1 - a.a0) * j / n), item_box) < clear
               for j in range(n + 1)):
            return f"its text or structure is too close to the arrow of step {a.n}"
    return None


def _join_clash(join: float, side: str, siblings: list[TailLayout], a0: float, a1: float, r_join: float,
                clear: float) -> str | None:
    """Whether a tail's join crowds its step's other tails: within `clear` (along the arc) of
    another's join, or an entering join downstream of a leaving one (along the step's travel)."""
    def frac(a: float) -> float:
        return (a - a0) / (a1 - a0)
    for t in siblings:
        d = r_join * abs(join - t.join)
        other = "entering" if t.side == "in" else "leaving"
        if d < clear:
            return f"it joins the arc {d:.1f} pt from {other} tail {t.index}"
        if side == "in" and t.side == "out" and frac(join) > frac(t.join):
            return f"it joins downstream of leaving tail {t.index}"
        if side == "out" and t.side == "in" and frac(join) < frac(t.join):
            return f"it joins upstream of entering tail {t.index}"
    return None
