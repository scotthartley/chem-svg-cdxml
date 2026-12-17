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

- Branches (style-spec.md §15.5; ours, unmeasured): a chain of straight steps on the ray from the
  circle's center through one position (or along `angle`), entering the cycle (arrows pointing in)
  or leaving it. Each arrow starts `clear` beyond the ink hull before it along the ray and is
  scheme.arrow_min_length long, or what its conditions need (their extent along the ray, plus
  conditions_pad at each end and the heads' room); the next position's ink hull sits `clear` beyond
  its far end. Conditions are horizontal, beside the arrow's middle (the scheme's: tail -> notch,
  an equilibrium's whole length), tail_text_gap from the shaft's ink: `above` on the side facing
  up (on a vertical ray, the right), `below` opposite; a lone `above` or `below` that crowds
  something takes the other side. Placed after the tails: a branch that crowds a position, a label,
  a tail or the circle's arrows tries ±15° and ±30° off the radial (not with `angle`), then arrows
  8 and 16 pt longer; still crowded, it keeps the radial and is reported (BranchLayout.clash).

Groups: species-<name>, numbers (number-<name>), captions (caption-<name>), cycle-arc-<n> (n from the start species round), cycle-plus-<i>,
cycle-in-<n>-<i> / cycle-out-<n>-<i> (the tail, then its text runs or its species group),
cycle-label-<n>, cycle-center, cycle-branch-<b>-<i> (branch b's step i in spec order: its arrow, then
its conditions' runs).
"""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field
from pathlib import Path as FsPath

from . import richtext
from .arrows import arc_arrow, arc_step_arrow, head_room, shaft_offset, step_arrow
from .ink import Ink, beyond, ink_of
from .geometry import Point, add, arc_point, arc_segments, box_gap, cubic_point, mul, point_box_dist, union_box, unit_vec
from .loop import side_facing
from .placed import Placed, Tag, add_loop, make_tag, place, tag_groups
from .preset import Preset, load_preset
from .row import axis_dy, center_under, number_baseline, plus
from .scene import Group, Path, TextRun
from .spec import Cycle, CycleBranch, CycleStep, Spec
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
class BranchStepLayout:
    i: int  # 1-based, in the branch's spec order
    kind: str
    tail: Point
    head: Point
    group: Group  # cycle-branch-<b>-<i>: the arrow, then its conditions' runs
    sources: list[str]
    targets: list[str]
    above: list[richtext.Line] = field(default_factory=list)
    below: list[richtext.Line] = field(default_factory=list)

    def translate(self, dx: float, dy: float) -> None:
        self.group.translate(dx, dy)
        self.tail, self.head = add(self.tail, (dx, dy)), add(self.head, (dx, dy))


@dataclass
class BranchLayout:
    index: int  # 1-based, in spec order
    side: str  # "in" (enters the cycle) | "out"
    angle: float  # the ray's direction, degrees counter-clockwise on screen from +x
    steps: list[BranchStepLayout]
    items: list[Placed]  # its species off the circle
    clash: str | None = None  # what it still crowds (None: clear)

    def translate(self, dx: float, dy: float) -> None:
        """Move its arrows, conditions and species (their numbers and '+' move with the cycle's)."""
        for st in self.steps:
            st.translate(dx, dy)
        for p in self.items:
            p.translate(dx, dy)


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
    branches: list[BranchLayout] = field(default_factory=list)
    labels: dict[int, list[richtext.Line]] = field(default_factory=dict)  # step -> its label's lines
    numbers: dict[str, Tag] = field(default_factory=dict)  # the text under each species: number, caption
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
        for b in self.branches:
            b.translate(dx, dy)
        lines = [ln for lns in self.labels.values() for ln in lns]
        runs = [r for ln in [*lines, *self.numbers.values(), self.center_text] if ln for r in ln.runs]
        runs += [r for r in self.pluses if not any(r is q for q in tail_pluses)]
        Group("", runs).translate(dx, dy)
        self.origin = add(self.origin, (dx, dy))


# --------------------------------------------------------------------------- solver


def _box_at(half: Point, p: Point):
    return (p[0] - half[0], p[1] - half[1], p[0] + half[0], p[1] + half[1])


def half_angles(R: float, theta: float, half: Point, clear: float,
                cut: tuple[float, float] = (0.0, 0.0)) -> tuple[float, float] | None:
    """(α counter-clockwise, α clockwise): how far round the circle of radius R, each way from θ,
    a point first lies `clear` from the box of half-extents `half` centered at θ, less `cut` (pt
    along the circle, each way: ink_cuts). None if it never does within a half turn (R too small
    for the box)."""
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
        for _ in range(26):  # step / 2^26: under 1e-9 rad
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if point_box_dist(arc_point(CENTER, R, theta + s * mid), box) >= clear else (mid, hi)
        out.append(max(hi - cut[len(out)] / R, 0.0))
    return out[0], out[1]


def ink_cuts(R: float, theta: float, half: Point, clear: float, ink: Ink) -> tuple[float, float]:
    """How much further (pt along the circle, each way as half_angles) an arrow end can come in
    from the box's `clear` point before it is `clear` from the species' ink (relative to the box
    center): an empty corner of the box. Scanned in toward θ every 0.5 pt, then every 0.02 pt;
    negative where a stroke's round end reaches past the box."""
    al = half_angles(R, theta, half, clear)
    if al is None:
        return 0.0, 0.0
    ink = ink.shifted(*arc_point(CENTER, R, theta))
    out = []
    for s, outer in zip((1.0, -1.0), al):
        L = outer * R  # arc length from θ to the box's clear point
        ds = [L - j * 0.5 for j in range(int(L / 0.5) + 1)] + [0.0]
        dist = ink.dists([arc_point(CENTER, R, theta + s * d / R) for d in ds])
        hit = next((j for j in range(len(ds)) if dist[j] < clear), None)
        if hit is None:  # the circle passes the ink by: the box's end, as without ink
            out.append(0.0)
            continue
        if hit == 0:  # a stroke's round end reaches past the box: out along the circle until clear
            extra = next((e * 0.02 for e in range(1, 200)
                          if ink.dist(arc_point(CENTER, R, theta + s * (L + e * 0.02) / R)) >= clear), 4.0)
            out.append(-extra)
            continue
        fine = [ds[hit - 1] - k * 0.02 for k in range(int((ds[hit - 1] - ds[hit]) / 0.02) + 2)]
        fd = ink.dists([arc_point(CENTER, R, theta + s * d / R) for d in fine])
        j = next((k for k in range(len(fine)) if fd[k] < clear), len(fine) - 1)
        out.append(L - fine[max(j - 1, 0)])
    return out[0], out[1]


def _lead_trail(al: tuple[float, float], sign: float) -> tuple[float, float]:
    """(α toward the travel, α against it)."""
    return (al[0], al[1]) if sign > 0 else (al[1], al[0])


def solve_thetas(R: float, halves: list[Point], clear: float, sign: float, theta0: float = math.pi / 2,
                 cuts: list[tuple[float, float]] | None = None):
    """(θk from θ0 (radians) with equal free arcs, (α ccw, α cw) per box, free angle per step),
    or None if a box swallows the circle or the boxes fill it. `cuts`: each box's ink_cuts."""
    n = len(halves)
    cuts = cuts or [(0.0, 0.0)] * n
    thetas = [theta0 + sign * 2 * math.pi * k / n for k in range(n)]
    new = thetas
    for _ in range(100):
        al = [half_angles(R, t, h, clear, cut) for t, h, cut in zip(thetas, halves, cuts)]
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


def _text_beyond(line: richtext.Line, anchor: Point, direction: Point, gap: float) -> None:
    """Move `line` so its ink box sits `gap` beyond `anchor` along the unit `direction`."""
    b = line.ink()
    _move_box_beyond(lambda dx, dy: line.shift(dx, dy), b, anchor, direction, gap)


def _move_box_beyond(shift, box, anchor: Point, direction: Point, gap: float) -> None:
    w, h = box[2] - box[0], box[3] - box[1]
    support = abs(direction[0]) * w / 2 + abs(direction[1]) * h / 2
    cx, cy = add(anchor, mul(direction, gap + support))
    shift(cx - (box[0] + box[2]) / 2, cy - (box[1] + box[3]) / 2)


def _slide_in(shift, ink: Ink, path: Path, away: Point, gap: float) -> Point:
    """Move a tail's item (its box already `gap` beyond the free end along the tail:
    _move_box_beyond) back along the tail (-away) until its ink's convex hull is `gap` from the
    tail's ink (path and head), straight-line: a structure met at an empty corner of its box, or a
    wide box met at a slant, comes in as close as one met square (the hull, so the tail never runs
    into a hollow). Returns the move made, to undo it."""
    ink = ink.hull()
    pts = _samples(path, 16)

    def d(t: float) -> float:
        return float(ink.shifted(-away[0] * t, -away[1] * t).dists(pts).min())
    if d(0.0) <= gap:
        return 0.0, 0.0
    t, step = 0.0, 0.5
    while t < 400.0 and d(t + step) > gap:
        t += step
    lo, hi = t, t + step
    for _ in range(20):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if d(mid) > gap else (lo, mid)
    shift(-away[0] * lo, -away[1] * lo)
    return -away[0] * lo, -away[1] * lo


def _label_lines(texts: list[str], R: float, a0: float, a1: float, preset: Preset, n: int,
                 ids: str = "cycle") -> list[richtext.Line]:
    """A step label inside the circle, on the inward line through the arc's middle: as far out
    as it goes with its ink at least label_gap inside the circle (every corner of its box). Several
    lines stack as a scheme's conditions (line_pitch, each centered) and move as one box."""
    mid = (a0 + a1) / 2
    gap = preset.cycle.label_gap
    size, src = preset.text.caption_size, f"{ids}-label:{n}"
    lines = ([richtext.layout_line(texts[0], 0.0, 0.0, size, preset, src)] if len(texts) == 1
             else richtext.layout_block(texts, 0.0, 0.0, size, preset, "center", src))
    b = richtext.lines_box(lines)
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
    for ln in lines:
        ln.shift(cx - (b[0] + b[2]) / 2, cy - (b[1] + b[3]) / 2)
    return lines


def solve(halves: list[Point], need: float, preset: Preset, sign: float, labels: list[list[str]],
          center_box=None, theta0: float = math.pi / 2, cuts: list[tuple[float, float]] | None = None,
          at: float | None = None):
    """The radius (module docstring) and its (θk, α per box, free angle), laid out with the boxes.
    `at`: that radius only, None if it does not fit."""
    cuts = cuts or [(0.0, 0.0)] * len(halves)
    c = preset.cycle

    def ok(R: float):
        s = solve_thetas(R, halves, c.clear, sign, theta0, cuts)
        if s is None or R * s[2] < need:
            return False
        boxes = [_box_at(h, arc_point(CENTER, R, t)) for t, h in zip(s[0], halves)]
        if any(box_gap(boxes[i], boxes[j]) < c.clear for i in range(len(boxes)) for j in range(i + 1, len(boxes))):
            return False
        lb = [richtext.lines_box(_label_lines(t, R, a0, a1, preset, k)) for k, (t, (a0, a1)) in
              enumerate(zip(labels, arc_ends(s[0], s[1], sign))) if t]
        texts = lb + ([center_box] if center_box else [])  # text beside text reads as one line
        return all(box_gap(a, b) >= c.label_clear for a in lb for b in boxes) and \
            all(box_gap(texts[i], texts[j]) >= c.label_pair_clear for i in range(len(texts)) for j in range(i + 1, len(texts))) and s

    if at is not None:
        return (at, ok(at)) if ok(at) else None
    lo, hi = 1.0, 40.0
    while not ok(hi):
        lo, hi = hi, hi * 1.5
        if hi > 1e5:
            raise ValueError("cycle: no radius fits these species")
    while hi - lo > 0.005:
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return hi, solve_thetas(hi, halves, c.clear, sign, theta0, cuts)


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


def _samples(path: Path, n: int = 8) -> list[Point]:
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


def _number(spec: Spec, p: Placed, preset: Preset) -> Tag | None:
    """The species' bold compound number and caption (placed.Tag), ink-centered under its ink,
    number_gap below."""
    ln = make_tag(spec, p.name, preset)
    if ln is None:
        return None
    b = p.group.ink_bbox()
    center_under(ln, b, number_baseline(b[3], [ln], preset))
    return ln


def _runs(ln: Tag | None) -> list[TextRun]:
    return ln.runs if ln is not None else []


def _stacked(theta: float) -> bool:
    """A position nearer 3 or 9 o'clock than 12 or 6 stacks its species (a column); others make a row."""
    return abs(math.cos(theta)) > abs(math.sin(theta)) + 1e-9


def _position(spec: Spec, names: list[str], placed: dict[str, Placed], numbers: dict[str, Tag | None],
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
                number_group: bool = True, boost: float = 0.0) -> CycleLayout:
    """Lay out `cyc` (the spec's cycle by default) centered on (0, 0). `placed`: drawers to use
    (shared by several cycles); `ids`: the group-id prefix; `face` (k, angle): turn the cycle so
    the middle of step k's arc (0-based from the start) sits at `angle` (radians), in place of
    `start_at`; `number_group`: add the `numbers` group; `boost`: pt added to every
    step's need (interacting cycles lengthen the arrows until meshed cycles clear each other). A
    tail that clashes with every try lengthens every arrow too, _TAIL_BOOST pt at a time up to
    _TAIL_BOOST_MAX (the arrow ends come in to the ink: style-spec.md §15.2); none clear: the
    layout without it."""
    preset = load_preset(spec.preset)
    base = placed if placed is not None else drawers(spec, base_dir, preset)
    first = None
    for j in range(int(_TAIL_BOOST_MAX / _TAIL_BOOST) + 1):
        trial = copy.deepcopy(base)
        out = _build_cycle(spec, name, cyc, trial, ids, face, number_group, boost + j * _TAIL_BOOST)
        first = first or (out, trial)
        if not any(t.clash for t in out.tails):
            break
    else:
        out, trial = first
    if placed is not None:  # the caller's drawers are the ones drawn
        placed.clear()
        placed.update(trial)
    return out


_TAIL_BOOST, _TAIL_BOOST_MAX = 4.0, 64.0


def _build_cycle(spec: Spec, name: str, cyc: Cycle | None, placed: dict[str, Placed], ids: str,
                 face: tuple[int, float] | None, number_group: bool, boost: float) -> CycleLayout:
    cyc = cyc or spec.cycle
    preset = load_preset(spec.preset)
    c = preset.cycle
    sign = -1.0 if cyc.direction == "clockwise" else 1.0
    positions = cyc.positions
    steps: list[CycleStep] = cyc.ordered_steps()
    theta0 = math.radians(cyc.start_deg)

    numbers: dict[str, Tag | None] = {}
    pluses: dict[int, list[TextRun]] = {}
    halves, inks = [], []
    for k, names in enumerate(positions):  # loops (style-spec.md §15.6): away from the center, at the equal-box angles
        for n in names:
            add_loop(placed[n], spec, preset, side_facing(theta0 + sign * 2 * math.pi * k / len(positions)))
    for n in cyc.tail_species + cyc.branch_species:
        add_loop(placed[n], spec, preset)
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
        inks.append(ink_of([placed[n].group for n in names] + [r for n in names for r in _runs(numbers[n])] + runs).hull())

    center_line = None
    if cyc.center:
        center_line = richtext.layout_line(cyc.center, 0.0, 0.0, preset.text.caption_size, preset, f"{ids}-center")
        b = center_line.ink()
        center_line.shift(-(b[0] + b[2]) / 2, -(b[1] + b[3]) / 2)

    need = max(preset.scheme.arrow_min_length + c.tail_room * max(len(tail_items(st.in_)), len(tail_items(st.out)))
               for st in steps) + boost
    labels, center_box = [st.label_lines for st in steps], center_line.ink() if center_line else None
    def lay(theta0: float):
        """The boxes' radius; then equal free arcs between arrow ends `clear` from each position's
        ink hull: ink_cuts measured at the last angles, until the angles move < 0.01 pt (at most 24
        rounds). A round that no longer fits (labels, box gaps) takes the radius up to the smallest that
        fits (to 0.1 pt), at most 20 % over the boxes'; past that it keeps the angles before. The ends are cut at the angles kept."""
        R, sol = solve(halves, need, preset, sign, labels, center_box, theta0)
        R0 = R
        for _ in range(24):
            cuts = [ink_cuts(R, t, h, c.clear, i) for t, h, i in zip(sol[0], halves, inks)]
            def at(r: float):
                return solve(halves, need, preset, sign, labels, center_box, theta0, cuts, at=r)
            got = at(R)
            if got is None:  # the smallest radius up to R0 · 1.2 that fits, to 0.1 pt
                lo, hi = R, R0 * 1.2
                if at(hi) is None:
                    break
                while hi - lo > 0.1:
                    mid = (lo + hi) / 2
                    lo, hi = (lo, mid) if at(mid) else (mid, hi)
                got = at(hi)
            moved = max(abs(a - b) for a, b in zip(got[1][0], sol[0])) * got[0]
            R, sol = got
            if moved < 0.01:
                break
        thetas = sol[0]  # the ends, wherever the angles settled: `clear` from the ink hull
        al = [half_angles(R, t, h, c.clear, ink_cuts(R, t, h, c.clear, i)) for t, h, i in zip(thetas, halves, inks)]
        return R, (thetas, al, sol[2])

    def turn(how, theta0: float, rounds: int):
        """Turn until step k's arc is centered on the face angle (boxes are upright, so iterate)."""
        R, sol = how(theta0)
        k, want = face
        for _ in range(rounds):
            a0, a1 = arc_ends(sol[0], sol[1], sign)[k]
            d = (want - (a0 + a1) / 2 + math.pi) % (2 * math.pi) - math.pi
            if abs(d) < 1e-5:
                break
            theta0 += d
            R, sol = how(theta0)
        return theta0, R, sol

    if face is None:
        R, (thetas, al, free) = lay(theta0)
    else:  # turned with the boxes first (cheap), then a few turns with the ends at the ink
        theta0, _, _ = turn(lambda t: solve(halves, need, preset, sign, labels, center_box, t), theta0, 12)
        theta0, R, (thetas, al, free) = turn(lay, theta0, 4)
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
        if st.label_lines:
            lns = _label_lines(st.label_lines, R, a0, a1, preset, k, ids)
            out.labels[k] = lns
            label_boxes.append(richtext.lines_box(lns))
            out.root.children.append(Group(f"{ids}-label-{k}", [r for ln in lns for r in ln.runs]))
    if center_line:
        out.center_text = center_line
        out.root.children.append(Group(f"{ids}-center", center_line.runs))
        label_boxes.append(center_line.ink())

    obstacles = boxes + label_boxes
    inks_of: dict[int, Ink] = {}  # obstacle index -> its ink, where a box overstates it (an earlier tail: its curve)
    hulls = [i.shifted(*arc_point(CENTER, R, t)) for i, t in zip(inks, thetas)]  # each position's ink hull, placed
    for k, (st, (a0, a1)) in enumerate(zip(steps, ends), 1):
        r_join = R + (preset.equilibrium.shaft_spacing / 2 if st.arrow_type != "forward" else 0.0)
        spacing = c.tail_room / (R * abs(a1 - a0))  # fraction of the arc between tails on one side
        for side, tails in (("in", st.in_), ("out", st.out)):
            items = tail_items(tails)
            for i, (text, species) in enumerate(items):
                frac = (c.tail_join_in - spacing * (len(items) - 1 - i) if side == "in"
                        else c.tail_join_out + spacing * i)
                lay = _place_tail(spec, out, placed, k, side, i + 1, text, species, a0, a1, frac, r_join, obstacles, hulls,
                                  inks_of, numbers)
                under = _runs(numbers.get(species))  # drawn in the numbers / captions groups, not the tail's
                inks_of[len(obstacles)] = ink_of([lay.group, *under])
                obstacles.append(union_box([lay.group.ink_bbox()] + [r.bbox() for r in under]))
                out.tails.append(lay)
                out.root.children.append(lay.group)

    for b, br in enumerate(cyc.branches, 1):
        lay = _place_branch(spec, out, placed, numbers, b, br, hulls, obstacles[len(boxes):],
                            {j - len(boxes): i for j, i in inks_of.items()})
        out.branches.append(lay)
        for st in lay.steps:
            inks_of[len(obstacles)] = ink_of([st.group])
            obstacles.append(st.group.ink_bbox())
            out.root.children.append(st.group)
        for p in lay.items:
            ink = ink_of([p.group] + _runs(numbers.get(p.name)))
            inks_of[len(obstacles)] = ink
            obstacles.append(union_box([p.group.ink_bbox()] + [r.bbox() for r in _runs(numbers.get(p.name))]))
            out.root.children.append(p.group)

    if any(numbers.values()):
        out.numbers = {n: ln for n, ln in numbers.items() if ln is not None}
    if out.numbers and number_group:
        out.root.children += tag_groups(out.numbers)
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
                obstacles: list, positions: list[Ink] = (), inks_of: dict | None = None,
                numbers: dict | None = None) -> TailLayout:
    """One tail, with the first of _TRIES whose path and item stay clear (module docstring). A species' number
    and caption (Tag) go under it and move with it, into `numbers`."""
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
    under: list[TextRun] = []  # the species' number and caption, moved and measured with it
    if p is not None:
        tag = _number(spec, p, preset)
        if tag is not None and numbers is not None:
            numbers[species] = tag
            under = tag.runs

    def shift_item(dx: float, dy: float) -> None:
        p.translate(dx, dy)
        Group("", extra + under).translate(dx, dy)

    def item_box() -> tuple:
        return union_box([p.group.ink_bbox()] + [r.bbox() for r in extra + under])
    arc_pts = [[arc_point(CENTER, out.radius, a.a0 + (a.a1 - a.a0) * j / max(2, int(out.radius * abs(a.a1 - a.a0) / 2)))
                for j in range(max(2, int(out.radius * abs(a.a1 - a.a0) / 2)) + 1)] for a in out.arcs]  # about every 2 pt
    first = None
    for f, turn, dj in _TRIES:
        radius, turn = c.tail_radius * f, turn if turn is not None else c.tail_turn
        fr = min(max(frac + away_mid * dj, 0.05), 0.95)
        join = a0 + fr * (a1 - a0)
        path, F, away, arc = tail_path(r_join, join, radius, turn, sign, incoming, preset, name, spec.arrow_head)
        def near() -> float:  # the item's ink hull to the nearest position hull or circle arrow
            hull = (ink_of([p.group, *extra, *under]) if p is not None else ink_of(ln.runs)).hull()
            return min([hull.gap(o) for o in positions] + [float(hull.dists(q).min()) for q in arc_pts] or [math.inf])
        if p is not None:
            _move_box_beyond(shift_item, item_box(), F, away, c.tail_text_gap)
            before = near()
            moved, mover = _slide_in(shift_item, ink_of([p.group, *extra, *under]), path, away, c.tail_text_gap), shift_item
            item = p.group
        else:
            ln = richtext.layout_line(text, 0.0, 0.0, preset.text.caption_size, preset, f"{out.ids}-{side}:{k}")
            _text_beyond(ln, F, away, c.tail_text_gap)
            before = near()
            moved, mover = _slide_in(ln.shift, ink_of(ln.runs), path, away, c.tail_text_gap), ln.shift
            item = ln.runs

        def check():
            box = item_box() if p is not None else ln.ink()
            hull = (ink_of([p.group, *extra, *under]) if p is not None else ink_of(ln.runs)).hull()
            return _tail_clash(path, box, obstacles, out, c.label_clear, hull, inks_of) or \
                _join_clash(join, side, siblings, a0, a1, r_join, c.tail_join_clear)
        def bad() -> bool:  # clashes, or slid nearer than `clear` to a position's ink or a circle arrow
            return bool(check()) or near() < min(before, c.clear)
        slid = 1.0  # the part of the slide kept: all of it, or as much as stays clear (bisected, 12 steps)
        if moved != (0.0, 0.0) and bad():
            mover(-moved[0], -moved[1])
            lo, hi, at = 0.0, 1.0, 0.0
            for _ in range(12):
                mid = (lo + hi) / 2
                mover(moved[0] * (mid - at), moved[1] * (mid - at))
                at = mid
                lo, hi = (lo, mid) if bad() else (mid, hi)
            mover(moved[0] * (lo - at), moved[1] * (lo - at))
            slid = lo
        clash = check()
        lay = TailLayout(k, side, i, join, r_join, radius, turn, F,
                         Group(name, [path] + ([item, *extra] if p is not None else item)), text, species, clash, arc,
                         path, ln, run, p)
        if first is None:
            first, first_slid = lay, slid
        if clash is None:
            break
    else:
        lay = first
        if p is not None:  # the species was moved by the later tries: put it back at the default
            path, F, away, _ = tail_path(r_join, lay.join, lay.radius, lay.turn, sign, incoming, preset, name, spec.arrow_head)
            _move_box_beyond(shift_item, item_box(), F, away, c.tail_text_gap)
            mx, my = _slide_in(shift_item, ink_of([p.group, *extra, *under]), path, away, c.tail_text_gap)
            shift_item(-mx * (1 - first_slid), -my * (1 - first_slid))
            lay.group.children = [lay.path, p.group, *extra]
    if p is not None:
        out.species[species] = p
    out.pluses += extra[:1]  # the CDXML writes it with the position pluses
    return lay


def _tail_clash(path: Path, item_box, obstacles: list, out: CycleLayout, clear: float, item: Ink | None = None,
                inks_of: dict | None = None) -> str | None:
    """What the tail touches: its path within `clear` of an obstacle box (species, labels, the
    center text, earlier tails), or its item within `clear` of one or of the circle's arrows. With
    `item` (the item's ink hull) the item is measured by it, not its box: an empty corner of the
    box may come nearer; `inks_of` (obstacle index -> ink) measures those obstacles by their ink."""
    pts = _samples(path)
    for j, b in enumerate(obstacles):
        if box_gap(item_box, b) < clear and (item is None or item.gap((inks_of or {}).get(j) or Ink.of_box(b)) < clear):
            return "its text or structure is too close to another item"
        if min(point_box_dist(q, b) for q in pts) < clear:
            return "its path runs too close to another item"
    for a in out.arcs:  # the circle's arrows, sampled about every 2 pt
        n = max(2, int(out.radius * abs(a.a1 - a.a0) / 2))
        qs = [arc_point(CENTER, out.radius, a.a0 + (a.a1 - a.a0) * j / n) for j in range(n + 1)]
        if any(point_box_dist(q, item_box) < clear for q in qs) and (item is None or item.dists(qs).min() < clear):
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


# --------------------------------------------------------------------------- branches

_BRANCH_TURNS = (0.0, 15.0, -15.0, 30.0, -30.0)  # degrees off the radial, tried in order
_BRANCH_LONGER = (0.0, 8.0, 16.0)  # pt added to every arrow, after the turns


def _place_branch(spec: Spec, out: CycleLayout, placed: dict[str, Placed], numbers: dict, b: int,
                  br: CycleBranch, hulls: list[Ink], others: list, inks_of: dict) -> BranchLayout:
    """Branch b (module docstring). `hulls`: each circle position's ink hull, placed; `others`: the
    boxes of the labels, the center text and the tails (indexed as `inks_of`, their ink)."""
    preset, c = out.preset, out.preset.cycle
    cyc = out.cycle
    side, chain = br.ends(cyc.members)
    end = br.positions[0 if side == "out" else -1][0]
    k_end = next(k for k, names in enumerate(cyc.positions) if end in names)
    theta = out.theta[end]
    P = arc_point(CENTER, out.radius, theta)
    steps = list(enumerate(br.steps, 1))
    steps = steps if side == "out" else steps[::-1]  # from the circle outward

    # each chain position in its own frame, its box centered on the origin
    places = []  # (names, pluses, hull relative to its center, current center)
    for names in chain:
        if len(names) == 1:
            p = placed[names[0]]
            numbers[names[0]] = _number(spec, p, preset)
            runs, bx = [], union_box([p.group.ink_bbox()] + [r.bbox() for r in _runs(numbers[names[0]])])
        else:
            runs, bx = _position(spec, names, placed, numbers, preset, False, len(out.pluses) + 1)
        dx, dy = -(bx[0] + bx[2]) / 2, -(bx[1] + bx[3]) / 2
        for n in names:
            placed[n].translate(dx, dy)
            Group("", _runs(numbers[n])).translate(dx, dy)
        Group("", runs).translate(dx, dy)
        for r in runs:
            out.pluses.append(r)
            out.root.children.append(Group(f"{out.ids}-plus-{len(out.pluses)}", [r]))
        hull = ink_of([placed[n].group for n in names] + [r for n in names for r in _runs(numbers[n])] + runs).hull()
        places.append([names, runs, hull, (0.0, 0.0)])

    def move(pl, to: Point) -> None:
        dx, dy = to[0] - pl[3][0], to[1] - pl[3][1]
        for n in pl[0]:
            placed[n].translate(dx, dy)
            Group("", _runs(numbers[n])).translate(dx, dy)
        Group("", pl[1]).translate(dx, dy)
        pl[3] = to

    conds = [(richtext.stacked_lines(st.above_lines, preset, f"{out.ids}-branch:{b}:{i}"),
              richtext.stacked_lines(st.below_lines, preset, f"{out.ids}-branch:{b}:{i}")) for i, st in steps]
    arcs_ink = ink_of([a.group for a in out.arcs])
    other_inks = [inks_of.get(j) or Ink.of_box(bx) for j, bx in enumerate(others)]

    def attempt(phi: float, longer: float, swap: list[bool]):
        """Lay the branch along direction phi (radians); (step layouts, clash)."""
        u = (math.cos(phi), -math.sin(phi))
        left = (u[1], -u[0])  # left of travel outward, on screen
        n_up = (1.0, 0.0) if abs(left[1]) < 1e-9 else left if left[1] < 0 else (-left[0], -left[1])
        before_hull, before_c = hulls[k_end], (0.0, 0.0)
        origin = P
        lays = []
        for j, ((i, st), (above, below), pl) in enumerate(zip(steps, conds, places)):
            t0 = beyond(before_hull, origin, u, c.clear)
            S = add(origin, mul(u, t0))
            ext = max([abs(u[0]) * (bx[2] - bx[0]) + abs(u[1]) * (bx[3] - bx[1])
                       for bx in (richtext.lines_box(ls) for ls in (above, below) if ls)], default=0.0)
            L = max(preset.scheme.arrow_min_length, ext + 2 * preset.scheme.conditions_pad
                    + head_room(st.arrow_type, preset, spec.arrow_head)) + longer
            E = add(S, mul(u, L))
            # the next position: its hull `clear` beyond E (its center on the ray)
            back = (-u[0], -u[1])
            t1 = beyond(pl[2], (0.0, 0.0), back, c.clear)  # center -> E along -u, from the hull's side
            move(pl, add(E, mul(u, t1)))
            tail, head = (S, E) if side == "out" else (E, S)
            g = step_arrow(st.arrow_type, tail, head, preset, f"{out.ids}-branch-{b}-{i}", spec.arrow_head)
            # conditions beside the middle (tail -> notch; an equilibrium's whole length)
            d = unit_vec(tail, head)
            notch = head if st.arrow_type.startswith("equilibrium") else \
                add(head, mul(d, -preset.head(spec.arrow_head).head_inset))
            M = mul(add(tail, notch), 0.5)
            gap = c.tail_text_gap + preset.arrow.shaft_width / 2 + shaft_offset(st.arrow_type, preset, spec.arrow_head)
            for lines, nv in ((above, n_up), (below, (-n_up[0], -n_up[1]))):
                if not lines:
                    continue
                if swap[j] and not (above and below):
                    nv = (-nv[0], -nv[1])
                bx = richtext.lines_box(lines)
                _move_box_beyond(lambda dx, dy, ls=lines: [ln.shift(dx, dy) for ln in ls], bx, M, nv, gap)
            g = Group(f"{out.ids}-branch-{b}-{i}", [g] + [r for ln in above + below for r in ln.runs])
            lays.append(BranchStepLayout(i, st.arrow_type, tail, head, g, st.sources, st.targets, above, below))
            origin, before_hull = pl[3], pl[2].shifted(*pl[3])
        return lays, _branch_clash(sorted(lays, key=lambda st: st.i), places, hulls, k_end, arcs_ink, other_inks, c, side)

    radial = math.radians(br.angle) if br.angle is not None else theta
    turns = (0.0,) if br.angle is not None else _BRANCH_TURNS
    first = None
    for longer in _BRANCH_LONGER:
        for turn in turns:
            phi = radial + math.radians(turn)
            swap = [False] * len(steps)
            lays, clash = attempt(phi, longer, swap)
            lone = [bool(a) != bool(bl) for a, bl in conds]
            if clash is not None and any(lone):  # a lone above / below takes the other side
                l2, c2 = attempt(phi, longer, lone)
                if c2 is None:
                    lays, clash, swap = l2, c2, lone
                else:
                    lays, clash = attempt(phi, longer, swap)
            if first is None:
                first = (phi, longer, list(swap), clash)
            if clash is None:
                break
        else:
            continue
        break
    else:
        phi, longer, swap, clash = first
        lays, clash = attempt(phi, longer, swap)
    items = [placed[n] for pl in places for n in pl[0]]
    for p in items:
        out.species[p.name] = p
    return BranchLayout(b, side, math.degrees(phi), sorted(lays, key=lambda st: st.i), items, clash)


def _branch_clash(lays: list[BranchStepLayout], places: list, hulls: list[Ink], k_end: int, arcs_ink: Ink,
                  others: list[Ink], c, side: str) -> str | None:
    """What a branch crowds: its species (ink hulls), arrows and conditions within `clear` of a circle
    position's hull (its own end's: arrows and conditions only past the first arrow's start, which
    sits `clear` from it) or the circle's arrows, or within label_clear of a label, the center text,
    a tail or an earlier branch; and its own conditions within label_clear of its species."""
    tol = 0.05
    mine = [("its species", pl[2].shifted(*pl[3])) for pl in places]
    arrows = [(f"its step {st.i} arrow", ink_of([st.group.children[0]])) for st in lays]
    texts = [(f"its step {st.i} conditions", ink_of([r for ln in st.above + st.below for r in ln.runs]))
             for st in lays if st.above or st.below]
    first = arrows[0][0] if side == "out" else arrows[-1][0]  # the arrow at the circle: `clear` from its end by construction
    for what, ink in mine + arrows + texts:
        for k, h in enumerate(hulls):
            if k == k_end and what == first:
                continue
            if ink.gap(h) < c.clear - tol:
                return f"{what} is too close to a species on the circle"
        if ink.gap(arcs_ink) < c.clear - tol:
            return f"{what} is too close to the circle's arrows"
        for o in others:
            if ink.gap(o) < c.label_clear - tol:
                return f"{what} is too close to a label, a tail or another branch"
    for what, ink in texts:
        for _, h in mine:
            if ink.gap(h) < c.label_clear - tol:
                return f"{what} is too close to its species"
    return None
