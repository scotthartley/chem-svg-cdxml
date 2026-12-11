"""Curved-arrow geometry (style-spec.md §4): the arrow record, its curve and head, and the rules a curve is judged by.

mechanism.py's planner chooses each arrow among candidate curves; this module holds what it measures them with:
- controls(): the one curve model, a cubic that leaves its tail along t0 and reaches its stroke end along t1;
  canonical() gives ChemDraw's arc and loop (§4.1, mech_basic_x*) in those terms;
- the hard constraints: aims, stroke_shown, head_spill, curve_shape (kinks, self-crossings, too little turning),
  stroke_length (detours), tangent_barb_stable; clear_along places a head head_gap from its target;
- clearance(): the one clearance rule, used by the planner and by geometry_checks.check_mechanism;
- curved_arrow(), head_marker(), fishhook_side(): the drawn arrow, also used by the CDXML writer.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from .geometry import (Point, add, angle_deg, box_center, cubic_point, dot, length, mul, perp, point_box_dist, point_in_polygon,
                       ray_box_exit, seg_point_dist, segment_box_dist, segment_distance, segments_cross, shift_box, sub, unit)
from . import colors
from .preset import Preset
from .parts import Parts, segments
from .scene import Group, Marker, Path
from .spec import CurvedArrow

# Arc handles: user decision 2026-10-26, smoothed. ChemDraw's tangent angles kept (63.8° and 72.8° off the
# chord at h 0.531), handle lengths refit so curvature runs evenly to the head instead of dipping mid-arc and
# spiking at it. mech_basic_x*: (0.261, 0.531) and (0.921, 0.256) / 0.531, i.e. ((0.26, 1.0), (0.92, 0.48)).
ARC_HANDLES = ((0.258, 0.987), (0.874, 0.770))
LOOP_HANDLES = ((1.19, 1.0), (1.45, 0.59))  # mech_basic_x*: (1.194, 1.311) and (1.446, 0.769) / 1.311
MISS_DEG = 10.0  # a head pointing farther than this off an unlabeled target's center counts as a clash
MISS_LABEL_DEG = 20.0  # the same for a labeled target's ink-box center (its head must also enter the box)
SAMPLES = 48  # Bézier segments for geometric checks
TANGENT_OFF = 30.0  # degrees: an arc whose exit is off square by no more than this stays (user decision 2026-11-05; unmeasured)
TANGENT_MIN_RADIUS = 0.17  # × bond_length: a tangent arrow bending tighter is a kink (user decisions 2026-11-05, 2026-12-10: the user's ChemDraw arrow, issues/fisher_s3.cdxml, bends at 0.18; unmeasured)
TANGENT_MAX_LENGTH = 1.6  # a tangent stroke's length ÷ chord: longer is a detour (fischer_over's 1.79; arcs are 1.27; unmeasured)
TANGENT_MIN_TURN = 35.0  # degrees of total turning: less doesn't read as a curved arrow (unmeasured)
TANGENT_MIN_BEND = 0.05  # a tangent fishhook's end bend (c1 off the end tangent) ÷ chord: less leaves its barb's side to noise (unmeasured)
AROUND_REACH = 2.0  # × bond_length: around_far_end looks this far past a reaction arrow's end (unmeasured)
MIN_STROKE = 2.0  # a stroke showing less than this × head_length beyond its head costs like a miss (user decision 2026-10-29; unmeasured)


def fishhook_side(c1: Point, c2: Point, p3: Point) -> float:
    """The side of a fishhook's barb: +1 on perp(end tangent), right of travel (y down), -1
    left. The barb goes on the side the curve bends toward (cdxml_writer: +1 is HalfRight)."""
    t = unit(sub(p3, c2 if length(sub(p3, c2)) > 1e-6 else c1))
    bend = add(sub(p3, mul(c2, 2)), c1)  # B''(1) / 6: the curve bends toward this side
    return -1.0 if dot(perp(t), bend) > 0 else 1.0


def head_marker(c1: Point, c2: Point, p3: Point, kind: str, preset: Preset) -> Marker:
    """The curved arrow's head in the marker frame (origin at stroke end p3, x along the end
    tangent); vertices as ChemDraw orders them. A fishhook's barb goes on the side the curve
    bends toward."""
    ca = preset.curved_arrow
    i, L = ca.head_inset, ca.head_length
    if kind == "two_electron":
        hw = ca.head_half_width
        return Marker(f"{preset.name}-head-2e", (("M", (i - L, hw)), ("L", (0.0, 0.0)), ("L", (i - L, -hw)), ("L", (i, 0.0))))
    s = fishhook_side(c1, c2, p3)
    o, b = ca.fishhook_offset, ca.fishhook_barb  # the stroke ends beside the axis, toward the barb
    return Marker(f"{preset.name}-head-fishhook-{'right' if s > 0 else 'left'}",
                  (("M", (0.0, -s * o)), ("L", (i - L, -s * o + s * b)), ("L", (i, -s * o))))


def head_polygon(c1: Point, c2: Point, p3: Point, kind: str, preset: Preset) -> list[Point]:
    """Head at stroke end p3 on the end tangent (c2 -> p3); vertices as ChemDraw orders them."""
    path = Path([("M", c1), ("C", c1, c2, p3)], fill=False, closed=False,
                marker_end=head_marker(c1, c2, p3, kind, preset))
    return path.head_leaves()[0].points


def curved_arrow(p0: Point, c1: Point, c2: Point, p3: Point, kind: str, preset: Preset,
                 name: str = "curved-arrow", color: str | None = None) -> Group:
    """Stroke p0 -> p3 (a cubic with controls c1, c2) with its head at p3 as an end marker;
    `color` ("#RRGGBB", None: black) inks both (highlight_x1.0)."""
    color = colors.ink(color)
    stroke = Path([("M", p0), ("C", c1, c2, p3)], fill=False, stroke=preset.curved_arrow.stroke_width,
                  closed=False, source=name, marker_end=head_marker(c1, c2, p3, kind, preset).colored(color),
                  color=color)
    return Group(name, [stroke])


@dataclass
class AtomRef:
    """An atom of a placed species, in scheme coordinates."""
    species: str
    idx: int
    p: Point
    box: tuple | None  # element ink box when labeled
    dots: list  # dots.DotSet, moved into scheme coordinates


@dataclass
class MechArrow:
    step: int
    index: int
    spec: CurvedArrow
    p0: Point
    c1: Point
    c2: Point
    p3: Point
    group: Group
    head: list[Point] = field(default_factory=list)
    tail_source: str = ""  # "lp" | "electron" | "bond"
    target: tuple = ()  # ("box", box) | ("point", p) | ("bond", a, b)
    target_atom: tuple | None = None  # (species, atom index) the head lands on, for atom targets
    target_dots: list = field(default_factory=list)  # that atom's dot centers
    bow: str = ""  # the side chosen, "left" | "right" of tail -> head (as overrides.arrows write it)
    crosses: tuple = ()  # ((a, b), ...): bonds its stroke may pass through (not a clash): a hook's target and ring bonds, a π line's own bond
    tangent: bool = False  # not ChemDraw's arc or loop (Candidate.canonical)
    square: Point | None = None  # a lone-pair tail: the pair's direction, a square exit (geometry_checks.check_mechanism)
    shaped: bool = False  # an override sets its approach or bulge (overrides.arrows)
    exit_dir: Point | None = None  # a square exit: the tail pair's or electron's direction, or the source bond's normal on the tail's side

    @property
    def s_shape(self) -> bool:
        """Whether the curve changes side of its chord: its controls lie on opposite sides."""
        n = perp(unit(sub(self.p3, self.p0)))
        return dot(sub(self.c1, self.p0), n) * dot(sub(self.c2, self.p0), n) < 0

    @property
    def tip(self) -> Point:
        return self.head[-1]

    def polyline(self, n: int = SAMPLES) -> list[Point]:
        key = (n, self.p0, self.c1, self.c2, self.p3)
        cached = self.__dict__.get("_poly")
        if cached is None or cached[0] != key:
            cached = (key, [cubic_point(self.p0, self.c1, self.c2, self.p3, k / n) for k in range(n + 1)])
            self.__dict__["_poly"] = cached
        return cached[1]

    def translate(self, dx: float, dy: float) -> None:
        """Move the arrow's group and its records together."""
        self.group.translate(dx, dy)

        def mv(p):
            return (p[0] + dx, p[1] + dy)
        self.p0, self.c1, self.c2, self.p3 = mv(self.p0), mv(self.c1), mv(self.c2), mv(self.p3)
        self.head = [mv(p) for p in self.head]
        self.target_dots = [mv(p) for p in self.target_dots]
        self.crosses = tuple(tuple(mv(p) for p in seg) for seg in self.crosses)
        if self.target and self.target[0] == "box":
            self.target = ("box", shift_box(self.target[1], (dx, dy)))
        elif self.target:
            self.target = (self.target[0], *(mv(p) for p in self.target[1:]))


def canonical(loop: bool, ca, soft: float = 1.0) -> tuple[float, float, float, float]:
    """ChemDraw's arc (loop) for a chord in the curve model: (exit degrees off the chord toward the bow, landing
    degrees off the chord away from it, tail handle ÷ chord, head handle ÷ chord), from ARC_HANDLES (LOOP_HANDLES)
    at the preset's curvature (loop_curvature) × soft."""
    (x0, y0), (x1, y1) = LOOP_HANDLES if loop else ARC_HANDLES
    h = soft * (ca.loop_curvature if loop else ca.curvature)
    return (math.degrees(math.atan2(y0 * h, x0)), math.degrees(math.atan2(y1 * h, 1 - x1)),
            math.hypot(x0, y0 * h), math.hypot(1 - x1, y1 * h))


def controls(tail: Point, t0: Point, end: Point, t1: Point, h0: float, h1: float) -> tuple[Point, Point]:
    """The one curve model: controls that leave `tail` along unit t0 and reach `end` along unit t1, the handles h0, h1
    long (pt). A C or an S, whichever those directions make."""
    return add(tail, mul(t0, h0)), sub(end, mul(t1, h1))


def _seg_box(a, b) -> tuple:
    return (min(a[0], b[0]), min(a[1], b[1]), max(a[0], b[0]), max(a[1], b[1]))
_BOX_EPS = 1e-6  # slack on box-gap pruning, so float noise in the exact test never decides a pair


def axis_gap_bound(p: tuple, q: tuple) -> float:
    """A lower bound of every distance between the contents of boxes p and q: the larger axis
    gap (cheaper than geometry.box_gap, for pruning)."""
    return max(p[0] - q[2], q[0] - p[2], p[1] - q[3], q[1] - p[3], 0.0)
DOT_CLEAR = 0.4  # × margin_width: a curved arrow's stroke clearance from dots (user decision 2026-12-10; unmeasured)
LABEL_CLEAR = 2.0  # × margin_width: a curved arrow's stroke clearance from labels (user decision 2026-11-06; unmeasured)
LABEL_GRAZE = 0.5  # pt: a curved arrow's stroke ink this near the label of an atom it leaves reads as touching it (unmeasured)
NEAR_COST = (0.25, 0.95)  # a margin shortfall's cost to the planner, from a graze to a near-touch; a touch costs 1 (unmeasured)


class Problem(str):
    """A clearance problem: its text, and for a margin shortfall the fraction of the margin missing (`short`, 0..1;
    None for a touch)."""
    short: float | None = None


def _near(text: str, gap: float, need: float) -> Problem:
    p = Problem(text)
    p.short = min(max(1.0 - gap / need, 0.0), 1.0) if need > 0 else 1.0
    return p


def cost(problems: list) -> float:
    """The planner's cost of clearance problems: 1 per touch; a margin shortfall NEAR_COST, more the deeper it is
    (a stroke 0.1 pt off a dot reads as touching it, one 1 pt off a label merely close)."""
    lo, hi = NEAR_COST
    return sum(1.0 if getattr(p, "short", None) is None else lo + (hi - lo) * p.short for p in problems)


def allowed_crossing(arrow: "MechArrow", c: Point, d: Point) -> bool:
    """Whether segment cd is a line of a bond the arrow may pass through (MechArrow.crosses): the
    forming π bond, and on a chair the shared atom's bonds between source and target (Planner.swept)."""
    if length(sub(d, c)) < 1e-9:
        return False
    for a, b in arrow.crosses:
        u, L = unit(sub(b, a)), length(sub(b, a))
        if abs(dot(unit(sub(d, c)), u)) > 0.999 and abs(dot(sub(c, a), perp(u))) < 0.3 * L \
                and all(-0.01 <= dot(sub(q, a), u) <= L + 0.01 for q in (c, d)):
            return True
    return False


class _Found(Exception):
    """clearance(first=True): a problem was found."""


class _First(list):
    def append(self, x) -> None:
        super().append(x)
        raise _Found


def clearance(arrow: "MechArrow", parts: dict[str, Parts], others: list["MechArrow"], pluses: list[tuple],
              preset: Preset, may_cross: frozenset = frozenset(), first: bool = False) -> list[str]:
    """_clearance; with `first`, only the first problem it finds (the planner: whether there is any)."""
    out = _First() if first else []
    try:
        _clearance(arrow, parts, others, pluses, preset, may_cross, out)
    except _Found:
        return list(out)
    return list({str(p): p for p in out}.values())


def _clearance(arrow: "MechArrow", parts: dict[str, Parts], others: list["MechArrow"], pluses: list[tuple],
               preset: Preset, may_cross: frozenset, out: list) -> None:
    """What the arrow runs into or passes too close to, as readable strings: the one clearance rule
    of the planner and geometry_checks.check_mechanism.

    - Touching: no part of the stroke or head may touch a bond, a reaction arrow's line, a label, a
      charge, a dot, a plus sign or another curved arrow (`others`).
    - Margins, per obstacle class, on the stroke away from its ends: bonds, charges, reaction-arrow
      lines and plus signs margin_width; labels LABEL_CLEAR × that; dots DOT_CLEAR × that; other
      curved arrows margin_width (both ways: this stroke from the whole other arrow, and the whole
      of this one from the other's stroke).
    - The end exemption: the stroke within head_length of its tail and of its stroke end keeps no
      margin from species (its own atom's label and dots lie there). The head and tail still keep
      margin_width from labels; a stroke grazing the label of an atom it leaves (LABEL_GRAZE) touches.
      Dots keep no end exemption: only the pair or electron the arrow leaves keeps no margin (a stroke
      skimming another pair, its target's too, reads as touching it: user decision 2026-12-10).
    - The crossing exemption: the stroke (not the head) may cross the bonds of MechArrow.crosses.
    - A plus sign the arrow ends at (fishhooks meeting there) is exempt near the ends only; `may_cross` names
      the parts (reaction arrows) the arrow may cross, though not pass within margin_width of.
    Pairs whose boxes are farther apart than the threshold are skipped: their distance can't be below it."""
    sw, margin = preset.curved_arrow.stroke_width, preset.lengths.margin_width
    ends = preset.curved_arrow.head_length
    pts = arrow.polyline()
    stroke, head = segments(pts), segments(arrow.head, True)
    far = [(a, b) for a, b in stroke if min(math.dist(q, x) for q in (a, b) for x in (arrow.p0, arrow.p3)) >= ends]
    allsegs = [(a, b, _seg_box(a, b)) for a, b in stroke + head]
    heads = allsegs[len(stroke):]
    fars = [(a, b, _seg_box(a, b)) for a, b in far]
    lp = preset.lone_pair  # the pair or electron it leaves, tail_gap off it
    own = lp.dot_radius + preset.curved_arrow.tail_gap + lp.dot_spacing if arrow.tail_source != "bond" else -1.0
    whole = _hull(allsegs)

    hulls: dict[int, tuple] = {}

    def hull(among) -> tuple:
        if id(among) not in hulls:
            hulls[id(among)] = (among, _hull(among))  # keep `among` alive, so its id stays its own
        return hulls[id(among)][1]

    def gap(among, c, d, limit) -> float:  # the least distance from segment cd to `among`, when under limit
        box, out = _seg_box(c, d), math.inf
        if not among or axis_gap_bound(hull(among), box) >= limit:
            return out
        for a, b, sb in among:
            if axis_gap_bound(sb, box) < limit:
                out = min(out, segment_distance(a, b, c, d))
        return out

    def box_gap(among, box, limit) -> float:
        if not among or axis_gap_bound(hull(among), box) >= limit:
            return math.inf
        return min((segment_box_dist(a, b, box) for a, b, sb in among if axis_gap_bound(sb, box) < limit), default=math.inf)

    leave = set(arrow.spec.source.atoms) - set(arrow.spec.target.atoms)
    for sp, pt in parts.items():
        if pt.reaction_arrow:  # one it may cross (may_cross) still may not skim it
            g = min((gap(allsegs, c, d, hw + sw / 2 + margin) - hw - sw / 2 for c, d, hw, _ in pt.bonds), default=math.inf)
            if g < 0:
                if sp not in may_cross:
                    out.append(f"crosses {sp}")
            elif g < margin:
                out.append(_near(f"passes {g:.2f} pt from {sp} (at least margin_width {margin}): try the other bow (overrides.arrows)", g, margin))
            continue
        leaving = {f"atom:{a.id}" for a in pt.mol.atoms if a.map in leave} if pt.mol is not None and leave else set()
        hit = near = None
        for c, d, hw, src in pt.bonds:  # the stroke may cross a crossed bond, the head may not
            crossed = allowed_crossing(arrow, c, d)
            if gap(heads if crossed else allsegs, c, d, hw + sw / 2) < hw + sw / 2:
                hit = (c, d, src)
                break
            if near is None and not crossed:
                g = gap(fars, c, d, hw + sw / 2 + margin) - hw - sw / 2
                if g < margin:
                    near = (g, c, d, src)
        if hit:
            out.append(f"crosses a bond of {sp} ({pt.bond_name(hit[2], hit[0], hit[1])})")
        elif near:
            out.append(_near(f"passes {near[0]:.2f} pt from a bond of {sp} ({pt.bond_name(near[3], near[1], near[2])}) "
                             f"(at least margin_width {margin})", near[0], margin))
        for box, text, src in pt.labels:
            lim = max(sw / 2 + LABEL_GRAZE, sw / 2 + LABEL_CLEAR * margin, margin)
            if axis_gap_bound(whole, box) >= lim:
                continue
            if box_gap(allsegs, box, sw / 2) < sw / 2:
                out.append(f"crosses the {sp} label {text!r}")
                continue
            d = box_gap([(a, b, _seg_box(a, b)) for a, b in stroke], box, sw / 2 + LABEL_GRAZE)
            if src in leaving and d < sw / 2 + LABEL_GRAZE:  # m4_carbene's fishhook from a C–H bond to the C dipping
                out.append(f"passes {d - sw / 2:.2f} pt from the {sp} label {text!r} (at least {LABEL_GRAZE})")  # onto the H (2026-12-02)
                continue
            d = box_gap(fars, box, sw / 2 + LABEL_CLEAR * margin) - sw / 2
            if d < LABEL_CLEAR * margin:
                out.append(_near(f"passes {d:.2f} pt from the {sp} label {text!r} (at least {LABEL_CLEAR * margin:.2f})", d, LABEL_CLEAR * margin))
                continue
            for end, d in (("head", box_gap(heads, box, margin)), ("tail", point_box_dist(arrow.p0, box))):
                if d < margin:
                    out.append(_near(f"{end} is {d:.2f} pt from the {sp} label {text!r} (margin_width {margin})", d, margin))
        for c, d, hw, _ in pt.charges:
            if gap(allsegs, c, d, hw + sw / 2) < hw + sw / 2:
                out.append(f"crosses a charge in {sp}")
                break
            if (g := gap(fars, c, d, hw + sw / 2 + margin) - hw - sw / 2) < margin:
                out.append(_near(f"passes {g:.2f} pt from a charge in {sp} (at least margin_width {margin})", g, margin))
                break
        for c, kind in pt.dots:
            lim, x, y = c.r + sw / 2, *c.center
            if axis_gap_bound(whole, (x, y, x, y)) >= lim + DOT_CLEAR * margin:
                continue
            on = f"on atom {c.source.split(':', 1)[-1]} of {sp}"
            d = min(seg_point_dist(c.center, a, b) for a, b, _ in allsegs)
            if d < lim:
                out.append(f"touches the {kind} {on}")
                continue
            if math.dist(c.center, arrow.p0) <= own:
                continue
            d = min(seg_point_dist(c.center, a, b) for a, b, _ in allsegs)
            if d < lim + DOT_CLEAR * margin:
                out.append(_near(f"passes {d - lim:.2f} pt from the {kind} {on} (at least {DOT_CLEAR * margin:.2f})", d - lim, DOT_CLEAR * margin))
    for box in pluses:
        ends_at = point_box_dist(arrow.tip, box) < preset.curved_arrow.head_gap + margin  # the end exemption only
        if box_gap(fars if ends_at else allsegs, box, sw / 2) < sw / 2:
            out.append("crosses a plus sign")
        elif (d := box_gap(fars, box, sw / 2 + margin) - sw / 2) < margin:
            out.append(_near(f"passes {d:.2f} pt from a plus sign (at least margin_width {margin})", d, margin))
    for o in others:
        theirs = [(a, b, _seg_box(a, b)) for a, b in segments(o.polyline()) + segments(o.head, True)]
        if axis_gap_bound(whole, _hull(theirs)) >= sw + margin:
            continue
        if any(gap(allsegs, c, d, sw) < sw for c, d, _ in theirs):
            out.append(f"crosses {o.group.id}")
            continue
        their_far = [(a, b, sb) for a, b, sb in theirs[:SAMPLES]
                     if min(math.dist(q, x) for q in (a, b) for x in (o.p0, o.p3)) >= ends]
        g = min([gap(fars, c, d, sw + margin) for c, d, _ in theirs] + [gap(allsegs, c, d, sw + margin) for c, d, _ in their_far],
                default=math.inf) - sw
        if g < margin:
            out.append(_near(f"passes {g:.2f} pt from {o.group.id} (at least margin_width {margin})", g, margin))


def _hull(segs: list) -> tuple:
    """The box of segments (a, b, box)."""
    return (min(s[2][0] for s in segs), min(s[2][1] for s in segs), max(s[2][2] for s in segs), max(s[2][3] for s in segs))


def around_far_end(arrow: MechArrow, parts: dict[str, Parts], L: float) -> bool:
    """Whether the stroke crosses a reaction arrow's line beyond the end away from the arrow's
    head, within AROUND_REACH × bond_length of that end: it goes round the reaction arrow where
    it could pass between it and its target (fischer_over step 3: user decision 2026-12-10)."""
    pts = arrow.polyline()
    for pt in parts.values():
        if not pt.reaction_arrow or not pt.bonds:
            continue
        c, d = pt.bonds[0][0], pt.bonds[0][1]
        u = unit(sub(d, c))
        span = [dot(sub(q, c), u) for b in pt.bonds for q in b[:2]]
        lo, hi = min(span), max(span)
        far = hi if abs(dot(sub(arrow.p3, c), u) - lo) < abs(dot(sub(arrow.p3, c), u) - hi) else lo
        n = perp(u)
        for a, b in zip(pts, pts[1:]):
            sa, sb = dot(sub(a, c), n), dot(sub(b, c), n)
            if sa * sb > 0 or sa == sb:
                continue
            x = dot(sub(add(a, mul(sub(b, a), sa / (sa - sb))), c), u)
            if (x > hi if far == hi else x < lo) and abs(x - far) < AROUND_REACH * L:
                return True
    return False


def stroke_length(arrow: MechArrow) -> float:
    """The stroke's length (sampled)."""
    pts = arrow.polyline()
    return sum(length(sub(b, a)) for a, b in zip(pts, pts[1:]))


def tangent_barb_stable(arrow: MechArrow) -> bool:
    """Whether a fishhook's end bends clearly enough for fishhook_side: c1 stands off the end
    tangent by at least TANGENT_MIN_BEND × chord (an S can have it almost on that line)."""
    t = unit(sub(arrow.p3, arrow.c2))
    return abs(dot(perp(t), sub(arrow.c1, arrow.c2))) >= TANGENT_MIN_BEND * length(sub(arrow.p3, arrow.p0))


def curve_shapes(p0s: list, c1s: list, c2s: list, p3s: list, n: int) -> list[tuple[float, float, float, bool, float, float]]:
    """_shape for many curves at once (numpy): the planner's candidates; also each one's net turning (degrees)."""
    import numpy as np  # loaded when first needed, as in preview
    P0, C1, C2, P3 = (np.asarray(x, float)[:, None, :] for x in (p0s, c1s, c2s, p3s))
    t = np.linspace(0.0, 1.0, n + 1)[None, :, None]
    u = 1 - t
    d1 = 3 * u * u * (C1 - P0) + 6 * u * t * (C2 - C1) + 3 * t * t * (P3 - C2)
    d2 = 6 * u * (C2 - 2 * C1 + P0) + 6 * t * (P3 - 2 * C2 + C1)
    pts = u ** 3 * P0 + 3 * u * u * t * C1 + 3 * u * t * t * C2 + t ** 3 * P3
    v = np.hypot(d1[..., 0], d1[..., 1])
    ok = v > 1e-9
    cross = np.abs(d1[..., 0] * d2[..., 1] - d1[..., 1] * d2[..., 0])
    with np.errstate(divide="ignore", invalid="ignore"):
        kappa = np.where(ok, cross / np.where(ok, v, 1.0) ** 3, np.inf)
        energy = np.where(ok, kappa * kappa * v, np.inf).sum(axis=1) / n
        w = d1 / np.where(ok, v, 1.0)[..., None]
    cosines = np.clip((w[:, 1:] * w[:, :-1]).sum(axis=2), -1.0, 1.0)
    signs = np.sign(w[:, :-1, 0] * w[:, 1:, 1] - w[:, :-1, 1] * w[:, 1:, 0])
    steps = np.degrees(np.arccos(cosines) * (ok[:, 1:] & ok[:, :-1]))
    turn = steps.sum(axis=1)
    curl = np.abs((steps * signs).sum(axis=1))  # net turning: an S's two bends cancel
    tight = kappa.max(axis=1)
    long = np.hypot(*np.moveaxis(np.diff(pts, axis=1), 2, 0)).sum(axis=1)
    chord = np.hypot(*np.moveaxis(P3[:, 0] - P0[:, 0], 1, 0))
    out = []
    for k in range(len(p0s)):
        loops = bool(turn[k] > 180.0) and _self_crossing(segments([tuple(q) for q in pts[k]]))
        out.append((float(1 / tight[k]) if tight[k] else math.inf, float(turn[k]), float(energy[k] * chord[k]), loops,
                    float(long[k]), float(curl[k])))
    return out


def curve_shape(p0: Point, c1: Point, c2: Point, p3: Point, n: int = SAMPLES) -> tuple[float, float, float, bool]:
    """(tightest radius, total turning in degrees, bending energy ∫κ²ds × chord, whether the curve
    crosses itself), sampled."""
    return _shape(p0, c1, c2, p3, n)[:4]


def _shape(p0: Point, c1: Point, c2: Point, p3: Point, n: int) -> tuple[float, float, float, bool, float]:
    """curve_shape, and the curve's length."""
    tight = turn = energy = 0.0
    pts = [cubic_point(p0, c1, c2, p3, k / n) for k in range(n + 1)]
    prev = None
    for k in range(n + 1):
        t = k / n
        u = 1 - t
        d1 = add(add(mul(sub(c1, p0), 3 * u * u), mul(sub(c2, c1), 6 * u * t)), mul(sub(p3, c2), 3 * t * t))
        d2 = add(mul(add(sub(c2, mul(c1, 2)), p0), 6 * u), mul(add(sub(p3, mul(c2, 2)), c1), 6 * t))
        v = length(d1)
        kappa = abs(d1[0] * d2[1] - d1[1] * d2[0]) / v ** 3 if v > 1e-9 else math.inf
        tight = max(tight, kappa)
        energy += kappa * kappa * v / n if kappa < math.inf else math.inf
        if prev is not None and v > 1e-9:
            turn += angle_deg(prev, d1)
        prev = d1 if v > 1e-9 else prev
    loops = turn > 180.0 and _self_crossing(segments(pts))  # turning less than a half circle, it can't
    long = sum(math.dist(a, b) for a, b in zip(pts, pts[1:]))
    return (1 / tight if tight else math.inf), turn, energy * length(sub(p3, p0)), loops, long


def _self_crossing(segs: list[tuple]) -> bool:
    """Whether two non-adjacent segments of a polyline cross. Segments whose boxes are apart
    (by more than float noise) can't, so only overlapping boxes reach segments_cross."""
    boxes = [_seg_box(a, b) for a, b in segs]
    for i in range(len(segs)):
        bi = boxes[i]
        for j in range(i + 2, len(segs)):
            if axis_gap_bound(bi, boxes[j]) <= _BOX_EPS and segments_cross(*segs[i], *segs[j]):
                return True
    return False


def apex(p0: Point, c1: Point, c2: Point, p3: Point, n: int = 24) -> float:
    """The curve's farthest distance from its chord p0 -> p3 (sampled)."""
    return max(seg_point_dist(cubic_point(p0, c1, c2, p3, k / n), p0, p3) for k in range(n + 1))


def stroke_shown(arrow: MechArrow) -> float:
    """The stroke's length outside its head: what the reader sees of it."""
    pts, head = arrow.polyline(), arrow.head
    return sum(length(sub(b, a)) for a, b in zip(pts, pts[1:]) if not (point_in_polygon(a, head) and point_in_polygon(b, head)))


def head_spill(arrow: MechArrow) -> float:
    """The stroke's length outside its head after it first enters it: a short arrow whose end bends more than its
    head is long pokes out of the head's side and hooks back (presentation_x1.0's E2 chair, 17 pt heads on 28 pt bonds)."""
    pts, head = arrow.polyline(), arrow.head
    inside = [point_in_polygon(q, head) for q in pts]
    first = next((k for k, x in enumerate(inside) if x), None)
    if first is None:
        return 0.0
    return sum(length(sub(b, a)) for k, (a, b) in enumerate(zip(pts[first:], pts[first + 1:]), first)
               if not (inside[k] and inside[k + 1]))


def clear_along(c: Point, d: Point, box: tuple | None, dots: list[Point], r: float, gap: float) -> float:
    """How far from c along the unit direction d a point first keeps `gap` from the box (c
    inside it; c itself when None) and from the edges of the dots of radius r, and stays clear
    beyond: the nearest distance, not along the line through c, so a diagonal approach keeps
    its full gap and a head never pokes between a pair's dots."""
    s = gap if box is None else 0.0
    if box is not None:  # past the exits tx, ty on each axis: dist(s)² = Σ (|d_i| max(0, s - t_i))²
        (t1, a1), (t2, a2) = sorted((ray_box_exit(c, (d[i], 0.0) if i == 0 else (0.0, d[i]), box), abs(d[i]))
                                    for i in (0, 1))
        s = t1 + gap / a1
        if s > t2:  # a slanted ray: both axes contribute, the larger root of the quadratic
            A, B = a1 * a1 + a2 * a2, a1 * a1 * t1 + a2 * a2 * t2
            s = (B + math.sqrt(max(A * gap * gap - (a1 * a2 * (t1 - t2)) ** 2, 0.0))) / A
    for q in dots:
        w = sub(q, c)
        along, R = dot(w, d), r + gap
        off2 = dot(w, w) - along * along
        if off2 < R * R:
            s = max(s, along + math.sqrt(R * R - off2))
    return s


def miss(arrow: MechArrow) -> float:
    """Degrees between the head's direction and the line from its tip to the target's center
    (0 for a bond target, whose tip is fixed)."""
    kind, data = arrow.target[0], arrow.target[1]
    if kind == "bond":
        return 0.0
    c = data if kind == "point" else box_center(data)
    t, w = sub(arrow.tip, arrow.p3), sub(c, arrow.tip)
    return math.degrees(math.acos(max(-1.0, min(1.0, dot(t, w) / (length(t) * length(w) or 1.0)))))


def aims(arrow: MechArrow, r: float) -> bool:
    """Whether the head points at its target: for a labeled atom, within MISS_LABEL_DEG of the
    element ink box's center, its line from the tip meeting the box without passing through one
    of the atom's dots (r their radius); otherwise within MISS_DEG of the target's center."""
    if arrow.target[0] != "box":
        return miss(arrow) <= MISS_DEG
    return miss(arrow) <= MISS_LABEL_DEG and _aims(arrow.tip, unit(sub(arrow.tip, arrow.p3)), arrow.target[1], arrow.target_dots, r)


def _aims(tip: Point, t: Point, box: tuple, dots: list[Point], r: float) -> bool:
    lo, hi = 0.0, math.inf  # slab test: where the ray tip + s t is inside the box
    for i in (0, 1):
        if abs(t[i]) < 1e-12:
            if not box[i] <= tip[i] <= box[i + 2]:
                return False
            continue
        a, b = (box[i] - tip[i]) / t[i], (box[i + 2] - tip[i]) / t[i]
        lo, hi = max(lo, min(a, b)), min(hi, max(a, b))
    if lo > hi:
        return False
    entry = add(tip, mul(t, lo))
    return all(seg_point_dist(q, tip, entry) >= r for q in dots)
