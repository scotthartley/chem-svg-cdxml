"""Curved arrows (style-spec.md §4): two-electron arrows and fishhooks on a step's reactants.

Exact (§4.1, mech_basic_x*, the same at every preset):
- The stroke is a cubic Bézier, stroke_width wide, with no fill. It ends at the head's notch.
- The head sits on the stroke's end tangent. A full head is a straight 4-vertex polygon: the
  tip, the corners head_length back at ±head_half_width, and the notch head_inset back. A
  fishhook head has 3 vertices (notch, barb, tip) with the barb fishhook_barb out, on the
  outside of the curve's end; its axis runs fishhook_offset to the side of the stroke end,
  away from the barb.

Hand-placed (§4.2, round placement defaults):
- Tail:
  - lp(n): tail_gap beyond the outer edge of the chosen pair, outward. The pair is the one
    facing the bow side and the target, or `tail_side`.
  - electron(n): the same, from the radical dot.
  - bond(a-b): bond_tail_gap off the bond axis at the drawn bond's midpoint (bond_mid: a label
    shortens it), on the bow side, or that far beyond the bond's second line when it lies on that
    side (inside a ring double bond). A π bond's arrow also starts beside its second line when the
    bow is on the other side, then crosses its own bond (Planner.tails). Two arrows from one bond
    prefer opposite sides (a π bond's: both on its second line); on the same side the second tail
    moves bond_tail_gap along the bond toward its target.
- Head: the tip points at the target, head_gap from it.
  - atom(n): the target is n's element ink box, or n's center when unlabeled. The tip keeps
    head_gap from the box and from n's dots, at the nearest point (clear_along), so it stops
    above a lone pair rather than between its dots; an unlabeled atom's tip may also stand FARTHER out.
  - between(a,b), already bonded: head_gap off the bond axis at its drawn midpoint, on either side.
  - between(a,b), not bonded: for a two-electron arrow, the atom that is not part of the
    source (lp(1) -> between(1,2) points at 2). For a fishhook, and with neither or both, the
    midpoint of a and b, where the bond forms; when a plus sign sits there, head_gap past its
    ink box on the bow side (fishhooks meeting there share that side, so their heads end at one
    spot; without a plus sign they meet from either side: user decisions 2026-12-10).
- Bow: away from the centroid of the species the arrow touches (a hook between two bonds of one
  ring: into the ring, user decision 2026-10-27). When the chord passes near the centroid, it bows
  up. plan_step also tries the other bow for every arrow, and the planner the other lone pairs.
  `bow: left|right` (relative to the tail -> head direction: the side it leaves toward) and
  `tail_side` override; `approach` and `bulge` shape it.
- Shape: one curve model for every arrow, controls(tail, t0, end, t1, h0, h1): it leaves the tail
  along t0 and reaches the stroke end along t1; a C or an S follows from those. Planner.candidates
  generates them (landings × exits × handles), each with a named cost (Candidate), and the planner
  takes the cheapest whose clearance it has checked, in order of a lower bound:
  - ChemDraw's arc (chord of a bond or more) or loop (shorter: ARC_HANDLES / LOOP_HANDLES, canonical()),
    and flatter (SOFTER), cost the miss of their landing from ChemDraw's for the chord;
  - any other curve: exits EXIT_FROM_CHORD and EXIT_FROM_SQUARE, handles HANDLES × chord;
  - exits off square (a pair's or electron's direction, a source bond's normal) cost beyond
    EXIT_FREE (a pair's or electron's may not pass TANGENT_OFF); bending energy, length beyond the
    chord (W_LENGTH: a shallow S over a deep arc), a kink, a detour, a loop curling past LOOP_TURN.
  A hook (an arrow onto a bond next to its source: a bond sharing one atom; lp(n) or electron(n)
  onto a bond on n; Planner.hook) is one of these curves: exits HOOK_EXITS off square (never the
  slant a bond's own-atom loop takes), landings HOOK_TILT off the target's normal on either side,
  both ends also slid RING_SLIDE away from the shared atom (W_SLIDE; inside a ring the slid ends
  cost nothing: user decision 2026-10-27), circular-arc handles at least HOOK_REACHES. Its stroke may
  pass through its target bond and back (W_CROSS per line) and over the shared atom's ring bonds
  between source and target (W_CROSS_OTHER: a chair's E2, phenoxy; Planner.ring_swept): that
  crossing isn't a clash (MechArrow.crosses). A head landing in the gap between bonds its tail sits
  in (C–H -> C–C, outside a ring) costs W_CRAMPED, so it goes through the bond and back instead
  (user choice 2026-10-26).
  Every arrow must aim (aims), show MIN_STROKE head lengths of stroke (stroke_shown) and not leave
  its head again (head_spill); a fishhook's barb must be stable (tangent_barb_stable). A clean
  curve round a reaction arrow's far end (around_far_end) costs W_AROUND (user decision 2026-12-10).
- Clearance (one rule for every arrow and for geometry_checks): arrow_fit.clearance().

The curve, its head and the constraints are in arrow_fit.py; this module chooses among the candidates.
"""

from __future__ import annotations

import copy
import itertools
import math
from dataclasses import dataclass, field

# AtomRef, MechArrow, curved_arrow and fishhook_side are also read from here (layout, cdxml_writer, compare.py)
from .arrow_fit import (MIN_STROKE, NEAR_COST, TANGENT_MAX_LENGTH, TANGENT_MIN_RADIUS, TANGENT_MIN_TURN, TANGENT_OFF,
                        AtomRef, MechArrow, allowed_crossing, canonical, curve_shapes, aims, around_far_end,
                        clear_along, clearance, controls, cost, curved_arrow, fishhook_side, head_spill, stroke_shown,  # noqa: F401
                        tangent_barb_stable)
from .dots import DotSet
from .geometry import (Point, add, angle_deg, box_center, dot, length, mul, perp, point_box_dist, ray_box_exit, rotate, segments_cross,
                       sub, unit)
from .preset import Preset
from .parts import Parts, segments
from .spec import ArrowOverride, CurvedArrow

SOFTER = (1.0, 0.75, 0.5)  # ChemDraw's arc or loop at its curvature × these (flatter)
PLAN_SAMPLES = 24  # Bézier segments for a candidate's shape (Planner.shape; arrow_fit.SAMPLES for the drawn arrow's checks)
SHAPE_BATCH = 64  # candidates whose shapes Planner.shape computes at once
RING_SLIDE = 0.25  # a hook's ends may move this × bond_length along their bonds, away from the shared atom (user choice 2026-10-27)
RING_SIZE = 8  # ring_center looks for rings of at most this many atoms

# The curve (every arrow): controls(tail, t0, end, t1, h0, h1). Candidates: landings (LAND_SCAN
# directions round an atom target; a bond's normal tilted LAND_TILT) × exits (ChemDraw's, EXIT_FROM_CHORD,
# EXIT_FROM_SQUARE) × handles (ChemDraw's, HANDLES). Each costs (Candidate): weights unmeasured, tuned on the gallery.
LAND_SCAN = 36  # approach directions round an atom target
LAND_TILT = (0.0, 10.0, -10.0, 20.0, -20.0)  # a bond target: degrees off its normal
FARTHER = (0.0, 1.5, 3.0)  # an unlabeled atom target: tip distances beyond head_gap, so a loop's head can stand off its bonds
W_FARTHER = 0.1  # per pt beyond head_gap
EXIT_FROM_CHORD = (45.0, 30.0, 20.0)  # flatter exits than ChemDraw's arc, degrees off the chord toward the bow
EXIT_FROM_SQUARE = (0.0, 15.0, -15.0, 30.0, -30.0)  # degrees off a square exit (the pair's direction, a bond's normal)
HANDLES = ((1 / 3, 1 / 3), (0.45, 0.45), (0.25, 0.25), (0.6, 0.6), (1.0, 0.25), (0.8, 0.35))  # (tail, head) × chord: then
# a long reach out of the tail and a short turn into the head (the user's ChemDraw arrow, issues 2026-12-10: 1.01 / 0.25)
W_CLEAR = 10.0  # a touch, or a broken constraint (aim, stroke shown, kink, detour, ...); a margin shortfall NEAR_COST of it
W_SIDE = 1.0  # a flipped bow, or a C bulging away from its bow
W_TAIL_SIDE = 2.4  # a π bond's arrow off its second line, a bond's second arrow on its first one's side: under a margin
# shortfall (user review 2026-12-10)
W_CANON_DEG = 1 / 20  # ChemDraw's arc (loop): per degree its landing misses ChemDraw's for the chord
W_SOFT = 1.0  # ChemDraw's arc (loop) at its curvature × SOFTER: per unit flatter
CANON_STEP = 1.0  # any other curve (user decision 2026-11-05: replace only bad exits)
W_TURN = 0.01  # any other curve: per degree its exit is off square
W_HANDLE = 0.1  # any other curve: per step down HANDLES (1/3 first: user decisions 2026-11-05, 2026-11-06)
EXIT_FREE = 30.0  # degrees off square that cost nothing (an arc within TANGENT_OFF stayed: user decision 2026-11-05)
W_EXIT = 0.1  # per (degree beyond EXIT_FREE)²: 34° costs 1.6; a loop from a bond pays none (ChemDraw's)
EXIT_CAP = 3.0  # at most: a bad exit is better than a touch (the old planner kept one when nothing clean left square)
W_LAND = 1.0  # per (degrees off a bond target's normal / 30)²
W_ENERGY = 0.03  # any other curve: per unit of bending energy (curve_shape: ChemDraw's arc 4.5, a flat arc 1.4, an S about 10)
LOOP_MIN_RADIUS = 0.035  # × chord: a loop bending tighter is a kink (ChemDraw's loop bends at 0.078 chord; unmeasured)
LOOP_TURN = 170.0  # degrees of net turning: ChemDraw's loop turns 168°; more curls into a hairpin (user review 2026-12-11)
W_OVERTURN = 0.1  # per degree beyond LOOP_TURN
W_LENGTH = 1.25  # per bond length an arc's stroke runs beyond its chord: a shallow S over a deep arc (user review 2026-12-11)
LENGTH_CAP = 2.0  # at most: under a margin shortfall (NEAR_COST), so a longer clean route still wins
HOOK_TILT = (0.0, 10.0, -10.0, 20.0, -20.0, 30.0, -30.0)  # a hook onto a bond: landings, degrees off its normal (a pass-through's
# head turns 30° toward the shared atom: user choice 2026-10-26, option D)
HOOK_EXITS = (0.0, 15.0, -15.0, 30.0, -30.0, 45.0, -45.0)  # a hook: exits, degrees off square (phenoxy's over the ring bond: 45°)
HOOK_REACHES = (0.35, 0.0, 0.65, 0.9)  # a hook's circular-arc handles: at least these × bond_length (a short hook still stands
# off its bond; 0.9 through the bond and back: user choices 2026-10-26, 2026-10-29), in rank order
W_SLIDE = 0.3  # a hook's end slid RING_SLIDE along its bond, or a ring hook's not slid (user choice 2026-10-27)
W_CRAMPED = 3.0  # a hook from a bond landing in the gap between bonds its tail sits in, inside the angle between the two bonds
# (outside a ring; a chair's ring bond between them leaves two gaps: user decision 2026-10-29): the head
# squeezes in beside the tail, so it goes through the bond and back (user choice 2026-10-26)
W_CROSS = 1.0  # per line of its target bond a hook's stroke passes through
W_CROSS_OWN = 3.0  # a π line's arrow back across its own bond: it must leave pointing away, so it doubles back (rare: more than
# W_TAIL_SIDE, user review 2026-12-11); more than a flip too (a bond's own-atom loop turns inside instead)
W_CROSS_OTHER = 2.0  # per line of another bond a hook sweeps over (a chair's ring bond, phenoxy's: user decisions 2026-10-29,
# 2026-12-10): more than going through the target and back (an E2's C–H -> C–C must not cross the CH₃'s other bonds)
W_AROUND = 2.0  # a stroke round a reaction arrow's far end (around_far_end): below a margin shortfall (user decision 2026-12-10)


# --------------------------------------------------------------------------- planning


@dataclass
class Candidate:
    """One curve for an arrow: it leaves `tail` along t0 and reaches the stroke end `end` along t1, its
    handles h0, h1 (pt). Its static cost, in planner units (a touch costs W_CLEAR):
    - canon: how far its exit, landing and handles are from ChemDraw's arc or loop for its chord;
    - exit_off, land_off: its exit off square, a bond target's landing off the bond's normal;
    - energy: its bending energy (W_ENERGY);
    - hard: W_CLEAR per broken constraint (aims, stroke_shown, head_spill, kink, detour, too little turning, a loop
      crossing itself, an unstable fishhook barb, a meeting fishhook bowing away from the plus sign's side); W_SIDE
      for a C bulging away from its bow (a flip);
    - near: the cost of its clearance from the species and plus signs (W_CLEAR × cost(clearance)).
    The side cost (W_SIDE) and the clearance from the step's earlier arrows are the planner's, per branch."""
    tail: Point
    t0: Point
    end: Point
    t1: Point
    h0: float
    h1: float
    bow: Point
    ds: object
    canonical: bool
    loop: bool
    canon: float
    exit_off: float
    land_off: float
    energy: float | None = None
    hard: float | None = None
    near: float | None = None
    target: tuple = ()
    dots: list = field(default_factory=list)
    sq: Point | None = None  # its square exit (MechArrow.exit_dir)
    crosses: tuple = ()  # the bonds its stroke may pass through (MechArrow.crosses)
    side: float = 0.0  # a bond source: the tail's side, ±1 against Planner.bond_normal
    hook: bool = False  # an arrow onto a bond next to its source (Planner.hook)
    blocked: bool = False  # its clearance from the species has a problem (near not yet known)
    arrow: MechArrow | None = None

    @property
    def bound(self) -> float:
        """The cost known before the curve is drawn: a lower bound on its total."""
        return self.canon + self.exit_off + self.land_off


class Planner:
    """Lays out one step's curved arrows. `atoms` maps atom-map numbers of the step's
    reactants to AtomRef; `bonds` holds the bonded map-number pairs; `centroids` gives each
    species' atom centroid; `parts` what the arrows should avoid. Each arrow tries both bow
    sides and each candidate lone pair and keeps the one with the fewest clashes, preferring
    the default (away from the centroid, the pair facing the bow and the target). `pluses`
    holds the plus signs' ink boxes (fishhooks that meet between two species)."""

    def __init__(self, preset: Preset, atoms: dict[int, AtomRef], bonds: set[frozenset],
                 centroids: dict[str, Point], parts: dict[str, Parts] | None = None,
                 pluses: list[tuple] | None = None, strict: bool = True):
        self.preset, self.atoms, self.bonds, self.centroids = preset, atoms, bonds, centroids
        self.parts, self.pluses, self.strict = parts or {}, pluses or [], strict
        self.bond_sides: dict[frozenset, float] = {}
        self.meet_sides: dict[frozenset, float] = {}  # fishhooks meeting at a plus sign: the side they share
        self.used_sets: set[int] = set()
        self.done: list[MechArrow] = []
        self.cache: dict[tuple, list[Candidate]] = {}  # Planner.candidates, per arrow, bows, tail sets and side

    def ref(self, m: int, text: str) -> AtomRef:
        if m not in self.atoms:
            raise ValueError(f"arrow endpoint {text}: no drawn atom with map number {m} in the step's reactants "
                             "(atoms inside an abbreviation cannot carry arrows)")
        return self.atoms[m]

    def anchors(self, arr: CurvedArrow) -> tuple[Point, Point]:
        """Rough source and target points, to choose the bow and the lone pair."""
        src = arr.source
        if src.kind == "bond":
            for m in src.atoms:
                self.ref(m, src.text)
            s0 = self.bond_mid(*src.atoms)
        else:
            r = self.ref(src.atoms[0], src.text)
            rad = [d for d in r.dots if d.kind == "radical"]
            s0 = rad[0].center if src.kind == "electron" and rad else r.p
        kind, data = self.target(arr)
        if kind == "bond":
            return s0, self.bond_mid(*arr.target.atoms)
        return s0, data.p

    def bond_mid(self, m1: int, m2: int) -> Point:
        """The midpoint of the drawn bond m1-m2: of its lines near the axis, which a label at
        either end shortens; the atoms' midpoint when no line lies there."""
        a, b = self.atoms[m1], self.atoms[m2]
        L, u = length(sub(b.p, a.p)), unit(sub(b.p, a.p))
        lo, hi = math.inf, -math.inf
        for c, d, _, _ in self.parts.get(a.species, Parts()).bonds:
            if length(sub(d, c)) < 1e-9 or abs(dot(unit(sub(d, c)), u)) < 0.999 \
                    or abs(dot(sub(c, a.p), perp(u))) > 0.3 * L:  # not this bond's lines (a ring's far side)
                continue
            s, t = sorted((dot(sub(c, a.p), u), dot(sub(d, a.p), u)))
            s, t = max(s, 0.0), min(t, L)
            if t > s:
                lo, hi = min(lo, s), max(hi, t)
        return add(a.p, mul(u, (lo + hi) / 2)) if lo < hi else mul(add(a.p, b.p), 0.5)

    def target(self, arr: CurvedArrow):
        dst, src = arr.target, arr.source
        if dst.kind == "atom":
            return "atom", self.ref(dst.atoms[0], dst.text)
        a, b = (self.ref(m, dst.text) for m in dst.atoms)
        if frozenset(dst.atoms) in self.bonds:
            return "bond", (a, b)
        own = set(src.atoms)
        outside = [r for m, r in zip(dst.atoms, (a, b)) if m not in own]
        if len(outside) == 1 and arr.type == "two_electron":
            return "atom", outside[0]
        mid = mul(add(a.p, b.p), 0.5)
        gap = self.preset.curved_arrow.head_gap
        box = next((bx for bx in self.pluses if point_box_dist(mid, bx) < gap), None)
        return "atom", AtomRef(a.species, -1, mid, box, [])

    def hook(self, arr: CurvedArrow, o: ArrowOverride) -> bool:
        """Whether the arrow is a hook: onto a bond next to its source (a bond sharing one
        atom with it; for lp(n) and electron(n), a bond on n: it leaves along the dots' direction,
        user review 2026-12-02). Others are one curve (Planner.candidates)."""
        if self.target(arr)[0] != "bond":
            return False
        shared = set(arr.source.atoms) & set(arr.target.atoms)
        return (arr.source.kind == "bond" and len(shared) == 1) or (arr.source.kind in ("lp", "electron") and bool(shared))

    def ring_center(self, arr: CurvedArrow) -> Point | None:
        """For an arrow from a bond onto an adjacent bond: the centroid of the smallest ring
        through both (a path from the source's far atom to the target's that avoids the shared
        atom, RING_SIZE atoms at most); None when they share no ring."""
        src, dst = arr.source, arr.target
        if src.kind != "bond" or dst.kind == "atom" or frozenset(dst.atoms) not in self.bonds:
            return None
        shared = set(src.atoms) & set(dst.atoms)
        if len(shared) != 1:
            return None
        (s,) = shared
        a, b = (next(m for m in e.atoms if m != s) for e in (src, dst))
        adj: dict[int, list[int]] = {}
        for e in self.bonds:
            x, y = tuple(e)
            adj.setdefault(x, []).append(y)
            adj.setdefault(y, []).append(x)
        prev, frontier = {a: a}, [a]
        while frontier and b not in prev:
            nxt = []
            for x in frontier:
                for y in adj.get(x, []):
                    if y != s and y not in prev:
                        prev[y] = x
                        nxt.append(y)
            frontier = nxt
        if b not in prev:
            return None
        ring, x = [s, b], b
        while x != a:
            x = prev[x]
            ring.append(x)
        if len(ring) > RING_SIZE:
            return None
        ps = [self.atoms[m].p for m in ring]
        return (sum(x for x, _ in ps) / len(ps), sum(y for _, y in ps) / len(ps))

    def vertex(self, arr: CurvedArrow) -> tuple[Point, Point, Point]:
        """A hook's shared atom and the unit directions from it to the source and target bonds."""
        (s,) = set(arr.source.atoms) & set(arr.target.atoms)
        c = self.atoms[s].p
        return c, *(unit(sub(self.atoms[next(m for m in e.atoms if m != s)].p, c)) for e in (arr.source, arr.target))

    def swept(self, arr: CurvedArrow, tail: Point | None = None) -> list[tuple[Point, Point]]:
        """The shared atom's other bonds whose direction lies inside the angle a cramped hook
        sweeps from its source bond to its target bond (the C3-C4 ring bond of an E2 on a chair):
        a pass-through crosses them too, which isn't a clash (user decision 2026-10-29). Each as
        (shared atom, the far end of its drawn line), from the species' drawn bond lines. With
        `tail`, the angle swept from the source bond past the tail's side to the target bond,
        which may pass 180° (over_ring)."""
        c, ua, ub = self.vertex(arr)
        if tail is None:
            inside = lambda v: _between(ua, ub, v)  # noqa: E731
        else:
            inside = lambda v: _swept_through(ua, ub, sub(tail, c), v)  # noqa: E731
        L = self.preset.lengths.bond_length
        out = []
        for p, q, _, _ in self.parts.get(self.atoms[next(iter(arr.source.atoms))].species, Parts()).bonds:
            if length(sub(q, p)) < 1e-9:
                continue
            u = unit(sub(q, p))
            if abs(dot(sub(c, p), perp(u))) > 0.25 * L:  # not a line of a bond on c
                continue
            near, far = sorted((p, q), key=lambda x: length(sub(x, c)))
            v = unit(sub(far, c))
            if length(sub(near, c)) > 0.5 * L or max(dot(v, ua), dot(v, ub)) > 0.99 or not inside(v) \
                    or any(abs(dot(u, w)) > 0.99 and dot(v, w) > 0 for w in (ua, ub)):  # a line of the source or target bond (a ring double bond's inner line)
                continue
            end = add(c, mul(v, dot(sub(far, c), v)))
            if all(angle_deg(v, unit(sub(e, c))) > 1.0 for _, e in out):
                out.append((c, end))
        return out

    def ring_swept(self, arr: CurvedArrow, tail: Point) -> list[tuple[Point, Point]]:
        """The ring bonds among swept(arr, tail): a hook may cross those (a chair's C3–C4 in an E2, user decision
        2026-10-29; phenoxy's C4–C5, 2026-12-10), not a substituent's bond (an E2's CH₃ C–H bonds)."""
        (sh,) = set(arr.source.atoms) & set(arr.target.atoms)
        ref = self.atoms[sh]
        pt = self.parts.get(ref.species)
        if pt is None or pt.mol is None:
            return []
        ox, oy = pt.offset
        rings = [unit(sub((pt.mol.atoms[m].x + ox, pt.mol.atoms[m].y + oy), ref.p))
                 for m, b in pt.mol.neighbors(ref.idx) if b.ring]
        return [x for x in self.swept(arr, tail) if any(angle_deg(unit(sub(x[1], ref.p)), w) < 5.0 for w in rings)]

    def default_bow(self, arr: CurvedArrow, o: ArrowOverride, s0: Point, p: Point) -> Point:
        u = unit(sub(p, s0))
        right = perp(u)  # y-down: perp() is the right-hand side of the travel direction
        ring = self.ring_center(arr) if self.hook(arr, o) else None
        if ring is not None:  # a ring hook: into the ring
            return right if dot(right, sub(ring, mul(add(s0, p), 0.5))) > 0 else mul(right, -1)
        species = {self.atoms[m].species for e in (arr.source, arr.target) for m in e.atoms if m in self.atoms}
        cs = [self.centroids[s] for s in species]
        c = (sum(x for x, _ in cs) / len(cs), sum(y for _, y in cs) / len(cs))
        d = dot(right, sub(mul(add(s0, p), 0.5), c))
        if abs(d) < 0.05 * length(sub(p, s0)):
            return right if right[1] < 0 or (abs(right[1]) < 1e-9 and right[0] > 0) else mul(right, -1)
        return right if d > 0 else mul(right, -1)

    def plan(self, step: int, index: int, arr: CurvedArrow, o: ArrowOverride, name: str,
             flip: bool = False) -> tuple[MechArrow, float] | None:
        """The arrow and its cost (planner units: W_CLEAR a touch). `flip` takes the other default bow; None when the
        bow left for it is ruled out (a plus sign's meeting side, or no exit toward a `bow` override's side)."""
        src = arr.source
        s0, p_anchor = self.anchors(arr)
        u0 = unit(sub(p_anchor, s0))
        b0 = self.default_bow(arr, o, s0, p_anchor)
        right = perp(u0)
        options = [(mul(b0, -1) if flip else b0, int(flip))]  # a `bow` override: it leaves toward that side (candidates)
        key = frozenset(src.atoms) if src.kind == "bond" else None
        sets: list = [None]
        if src.kind in ("lp", "electron"):
            ref = self.ref(src.atoms[0], src.text)
            kind = "pair" if src.kind == "lp" else "radical"
            sets = [d for d in ref.dots if d.kind == kind and id(d) not in self.used_sets] or \
                   [d for d in ref.dots if d.kind == kind]
            if not sets:  # the atom has none (electrons.py reports it): start beside the atom
                sets = [DotSet(ref.idx, kind, add(ref.p, mul(u0, self.preset.radical.distance)), u0,
                               "", [])]
            if o.tail_side:
                sets = [d for d in sets if d.side == o.tail_side]
                if not sets:
                    hint = ("" if ref.box else f"; on an unlabeled atom each {kind} sits on the largest bond gap's "
                            "bisector, so rotate the species (orientation.rotate) to move it")
                    raise ValueError(f"step {step} arrows[{index}]: tail_side {o.tail_side!r}: atom {src.atoms[0]} "
                                     f"has no {kind} there (has: {', '.join(d.side for d in ref.dots if d.kind == kind)})"
                                     f"{hint}")
        # fishhooks meeting past a plus sign share a side, so both heads end at one spot; elsewhere
        # they meet at the forming bond's midpoint from either side (user decisions 2026-12-10)
        meet = self.meeting(arr)
        if meet is not None and meet[0] in self.meet_sides and self.strict:
            options = [(b, f) for b, f in options if (1.0 if dot(meet[1], b) >= 0 else -1.0) == self.meet_sides[meet[0]]]
        if not options:
            return None

        def ranked(bow: Point) -> list:  # the tail sets, the one facing the bow and the target first
            return sorted(sets, key=lambda d: 0.0 if d is None else -(dot(d.direction, bow) + 0.5 * dot(d.direction, u0)))

        best, total, L = None, math.inf, self.preset.lengths.bond_length
        for bow, f in options:
            base = W_SIDE * f
            cands = self.candidates(step, index, arr, o, name, bow, ranked, s0, p_anchor, meet)
            for i, c in enumerate(cands):
                if base + c.bound >= total:
                    break  # sorted by bound: nothing later can win
                self.shape(cands, i, o)
                if base + c.bound + c.energy + c.hard >= total:
                    continue
                self.settle(c, step, index, arr, o, name, meet)
                t = base + c.bound + c.energy + c.hard
                if t >= total:
                    continue
                least = W_CLEAR * NEAR_COST[0]  # the least a clearance problem costs
                if c.near is None and t + least >= total:  # any problem rules it out: is there one?
                    if c.blocked or clearance(c.arrow, self.parts, [], self.pluses, self.preset, first=True):
                        c.blocked = True
                        continue
                    c.near = W_AROUND if around_far_end(c.arrow, self.parts, L) else 0.0
                if c.near is None:
                    near = clearance(c.arrow, self.parts, [], self.pluses, self.preset)
                    c.near = W_CLEAR * cost(near) + (W_AROUND if not near and around_far_end(c.arrow, self.parts, L) else 0.0)
                t += c.near
                if t >= total:
                    continue
                t += W_CLEAR * cost(clearance(c.arrow, {}, self.done, [], self.preset, first=t + least >= total))
                if t < total:
                    best, total = c, t
        if best is None:
            return None  # no curve leaves this bow's side toward a `bow` override's side
        arrow = best.arrow
        # its bow is the side it leaves toward: an S ends on the other side
        arrow.bow = "right" if dot(sub(arrow.c1, arrow.p0), right) >= 0 else "left"
        if key is not None:
            self.bond_sides.setdefault(key, best.side)
        if meet is not None:
            self.meet_sides.setdefault(meet[0], 1.0 if dot(meet[1], best.bow) >= 0 else -1.0)
        if best.ds is not None:
            self.used_sets.add(id(best.ds))
        self.done.append(arrow)
        return arrow, total

    def tails(self, arr: CurvedArrow, ds, bow: Point, s0: Point, p_anchor: Point, hook: bool) -> list[tuple]:
        """Where the arrow may start: (tail, square exit, placement cost, bonds its stroke may cross, side). A pair's or
        electron's: tail_gap beyond the dots, leaving along their direction. A bond's (bond_tail): on the bow side,
        leaving along the bond's normal there, side ±1 against bond_normal; a π bond's arrow also from beside its
        second line when the bow is on the other side, then across its own bond (user review 2026-12-11: both of
        m4_carbene's arrows from the ring's π line). Costs: W_TAIL_SIDE for a π bond's arrow off its second line, or a
        bond's second arrow on its first one's side; a hook's tail also slides RING_SLIDE away from the shared atom,
        W_SLIDE unless it starts inside a ring (where sliding is the rule, user choice 2026-10-27)."""
        src, P = arr.source, self.preset
        if src.kind != "bond":
            return [(add(ds.center, mul(ds.direction, P.lone_pair.dot_radius + P.curved_arrow.tail_gap)), ds.direction,
                     0.0, (), 0.0)]
        nb = self.bond_normal(src)
        b_s = 1.0 if dot(nb, bow) >= 0 else -1.0
        pi = self.pi_side(src, s0)
        pi_s = None if pi is None else 1.0 if dot(nb, pi) >= 0 else -1.0
        first = self.bond_sides.get(frozenset(src.atoms))
        ring = self.ring_center(arr) if hook else None
        a, b = (self.atoms[m].p for m in src.atoms)
        slides = [0.0]
        if hook:
            (sh,) = set(src.atoms) & set(arr.target.atoms)
            away = unit(sub(self.atoms[next(m for m in src.atoms if m != sh)].p, self.atoms[sh].p))
            slides.append(RING_SLIDE * P.lengths.bond_length)
        out = []
        for s in [b_s] + ([pi_s] if pi_s is not None and pi_s != b_s else []):
            side = mul(nb, s)
            same = first == s
            c0 = W_TAIL_SIDE * ((s != pi_s) if pi_s is not None else same)
            inward = ring is not None and dot(side, sub(ring, s0)) > 0
            for k in slides:
                tail = self.bond_tail(src, add(s0, mul(away, k)) if k else s0, side, p_anchor, same)
                out.append((tail, side, c0 + (W_SLIDE if bool(k) != inward else 0.0) + (W_CROSS_OWN if s != b_s else 0.0),
                            ((a, b),) if s != b_s else (), s))
        return out

    def candidates(self, step, index, arr, o, name, bow, ranked, s0, p_anchor, meet) -> list[Candidate]:
        """Every candidate curve for the arrow (module docstring), cheapest bound first; cached across the joint
        search's branches (the same bow, tail sets and the side its bond's earlier arrow took)."""
        hook = self.hook(arr, o)
        sets = tuple(id(d) for d in ranked(bow))
        key = (step, index, bow, sets, self.bond_sides.get(frozenset(arr.source.atoms)) if arr.source.kind == "bond" else None)
        if key in self.cache:
            return self.cache[key]
        P = self.preset
        ca, r, L = P.curved_arrow, P.lone_pair.dot_radius, P.lengths.bond_length
        src = arr.source
        tkind, tdata = self.target(arr)
        right = perp(unit(sub(p_anchor, s0)))
        wanted = None if not o.bow else right if o.bow == "right" else mul(right, -1)
        come = {"top": (0.0, 1.0), "bottom": (0.0, -1.0), "left": (1.0, 0.0), "right": (-1.0, 0.0)}.get(o.approach)
        bulge = o.bulge or 1.0
        out: list[Candidate] = []
        meet_side = None if meet is None else meet[1] if dot(meet[1], bow) >= 0 else mul(meet[1], -1)
        farther = (0.0,)
        # where the head lands: (travel direction at the tip, tip, its cost: off a bond's normal, slid, farther out)
        if tkind == "bond":
            a, b = tdata
            m = self.bond_mid(*arr.target.atoms)
            nb = perp(unit(sub(b.p, a.p)))
            slides, ring = [(0.0, 0.0)], None
            if hook:  # a hook's tip also slides RING_SLIDE out along the bond, away from the shared atom
                (sh,) = set(src.atoms) & set(arr.target.atoms)
                fb = b if a.idx == self.atoms[sh].idx else a
                slides.append(mul(unit(sub(fb.p, self.atoms[sh].p)), RING_SLIDE * L))
                ring = self.ring_center(arr)
            landings = []
            for sgn, v in itertools.product((1.0, -1.0), slides):
                n = mul(nb, sgn)
                if come is not None and dot(n, come) > 0:  # the tip sits on the side the head comes in from
                    continue
                inward = ring is not None and dot(n, sub(ring, m)) > 0
                tip = add(add(m, v), mul(n, ca.head_gap))
                slid = W_SLIDE if (v != (0.0, 0.0)) != inward else 0.0
                landings += [(rotate(mul(n, -1), tilt), tip, W_LAND * (tilt / 30) ** 2 + slid)
                             for tilt in (HOOK_TILT if hook else LAND_TILT)]
            target = ("bond", a.p, b.p)
            dots: list = []
            hook_cross = ((a.p, b.p),) if hook else ()  # a hook may pass through its target bond and curl back
        else:
            hook_cross = ()
            if tdata.idx == -1 and tdata.box:  # a plus sign where fishhooks meet: just past it, on the bow side
                d = meet_side
                c = box_center(tdata.box)
                target = ("point", add(c, mul(d, ray_box_exit(c, d, tdata.box) + ca.head_gap)))
            else:
                target = ("box", tdata.box) if tdata.box else ("point", tdata.p)
            dots = [q for d in tdata.dots for q in d.dots]
            box = target[1] if target[0] == "box" else None
            c = box_center(box) if box else target[1]

            def tip_at(th: float, extra: float = 0.0) -> tuple[Point, Point]:
                t1 = (math.cos(th), math.sin(th))
                return t1, add(c, mul(t1, -clear_along(c, mul(t1, -1), box, dots, r, ca.head_gap + extra)))

            def allowed(t1: Point) -> bool:
                if come is not None and angle_deg(t1, come) > 45.0 + 1e-6:
                    return False
                return meet_side is None or dot(t1, meet_side) < 0  # fishhooks meet past the plus sign on the bow side
            farther = FARTHER if box is None else (0.0,)  # a label's head stops at its ink box
            landings = [(*tip_at(2 * math.pi * k / LAND_SCAN, x), W_FARTHER * x) for x in farther for k in range(LAND_SCAN)]
            landings = [x for x in landings if allowed(x[0])]
        for ds in ranked(bow):
            for tail, sq, place, own_cross, side in self.tails(arr, ds, bow, s0, p_anchor, hook):
                crosses = own_cross + hook_cross
                if hook and src.kind == "bond":  # and the shared atom's ring bonds it sweeps over (a chair's, phenoxy's)
                    crosses += tuple(self.ring_swept(arr, tail))
                loop = length(sub(p_anchor, tail)) < L
                pinch = None  # a hook from a bond, its tail inside the angle between its bond and the target bond (outside a
                # ring): a tip in the same gap between the shared atom's bonds lands beside its tail
                if hook and src.kind == "bond" and self.ring_center(arr) is None:
                    vc, ua, ub = self.vertex(arr)
                    if _between(ua, ub, sub(tail, vc)):
                        pinch = (vc, ua, ub, [unit(sub(e, vc)) for _, e in self.swept(arr)])
                shapes = [canonical(loop, ca, soft) for soft in SOFTER]  # ChemDraw's, then flatter (W_SOFT)
                exact = []  # an atom target: the landings where one of them lands exactly
                for (a0, a1, _, _), extra in itertools.product(shapes, farther) if tkind != "bond" else ():
                    def miss_at(th: float, a1=a1, extra=extra) -> float:  # the signed angle from the landing to ChemDraw's for its chord
                        t1, tip = tip_at(th, extra)
                        u = unit(sub(sub(tip, mul(t1, ca.head_inset)), tail))
                        cl = _dirn(u, perp(u) if dot(perp(u), bow) >= 0 else mul(perp(u), -1), -a1)
                        return math.atan2(t1[0] * cl[1] - t1[1] * cl[0], dot(t1, cl))
                    ths = [2 * math.pi * k / (2 * LAND_SCAN) for k in range(2 * LAND_SCAN + 1)]
                    fs = [miss_at(th) for th in ths]
                    for k in range(2 * LAND_SCAN):
                        if fs[k] * fs[k + 1] > 0 or abs(fs[k] - fs[k + 1]) > math.pi / 2:  # no root, or a wrap
                            continue
                        lo, hi, f_lo = ths[k], ths[k + 1], fs[k]
                        for _ in range(30):
                            mid = (lo + hi) / 2
                            f_mid = miss_at(mid)
                            lo, hi, f_lo = (lo, mid, f_lo) if f_lo * f_mid <= 0 else (mid, hi, f_mid)
                        t1, tip = tip_at((lo + hi) / 2, extra)
                        if allowed(t1):
                            exact.append((t1, tip, W_FARTHER * extra))
                k0, k1 = shapes[0][2:]
                for t1, tip, land_off in exact + landings:
                    if pinch is not None and _between(pinch[1], pinch[2], sub(tip, pinch[0])) and \
                            not any(_between(unit(sub(tail, pinch[0])), unit(sub(tip, pinch[0])), w) for w in pinch[3]):
                        land_off += W_CRAMPED  # its head beside its tail (C–H -> C–C): through the bond and back instead
                    end = sub(tip, mul(t1, ca.head_inset))
                    chord = length(sub(end, tail))
                    if chord < ca.head_length:
                        continue
                    u = unit(sub(end, tail))
                    n = perp(u) if dot(perp(u), bow) >= 0 else mul(perp(u), -1)

                    def leaves(t0: Point) -> tuple[float, float] | None:  # (degrees off square, its cost); None: ruled out
                        off = angle_deg(t0, sq)
                        if src.kind == "bond" and off >= 90.0:
                            return None  # a bond's arrow starts out pointing away from it (user review 2026-12-11)
                        if src.kind != "bond" and off > TANGENT_OFF + 0.01:
                            return None  # a lone pair's or radical's arrow leaves within TANGENT_OFF of square
                        if wanted is not None and dot(t0, wanted) < 0:
                            return None  # a `bow` override: it leaves toward that side
                        return off, 0.0 if loop and not hook else min(W_EXIT * max(0.0, off - EXIT_FREE) ** 2, EXIT_CAP)  # a bond's own-atom loop: ChemDraw's slant

                    def add_cand(t0, h0, h1, chemdraw, canon, x_off):
                        out.append(Candidate(tail, t0, end, t1, h0 * bulge, h1 * bulge, bow, ds, chemdraw, loop, canon,
                                             x_off, land_off + place, target=target, dots=dots, sq=sq, crosses=crosses,
                                             side=side, hook=hook))
                    for soft, (a0, a1, x0, x1) in zip(SOFTER, shapes):  # ChemDraw's arc (loop), and flatter
                        t0 = _dirn(u, n, a0)
                        if (lv := leaves(t0)) is not None:
                            add_cand(t0, x0 * chord, x1 * chord, True,
                                     W_CANON_DEG * angle_deg(t1, _dirn(u, n, -a1)) + W_SOFT * (1 - soft), lv[1])
                    exits = [_dirn(u, n, shapes[0][0])] + [_dirn(u, n, x) for x in EXIT_FROM_CHORD] \
                        + [rotate(sq, x) for x in (HOOK_EXITS if hook else EXIT_FROM_SQUARE)]
                    seen: list = []
                    for t0 in exits:  # any other curve
                        if any(angle_deg(t0, x) < 3.0 for x in seen) or (lv := leaves(t0)) is None:
                            continue
                        seen.append(t0)
                        for hk, (x0, x1) in enumerate(() if hook else HANDLES + ((k0, k1),)):  # a hook: circular arcs below
                            if hk == len(HANDLES) and t0 is exits[0]:
                                continue  # ChemDraw's (above)
                            add_cand(t0, x0 * chord, x1 * chord, False, CANON_STEP + W_TURN * lv[0] + W_HANDLE * hk, lv[1])
                        if hook:  # a hook: a circular arc's handles for its turn, at least HOOK_REACHES bond lengths
                            th = math.radians(angle_deg(t0, t1))
                            arc = chord * (1 / 3 if th < 1e-6 else 2 / 3 * math.tan(th / 4) / math.sin(th / 2))
                            for hk, reach in enumerate(HOOK_REACHES):
                                k = max(arc, reach * L)
                                add_cand(t0, k, k, False, W_TURN * lv[0] + W_HANDLE * hk, lv[1])
        out.sort(key=lambda c: c.bound)
        self.cache[key] = out
        return out

    def shape(self, cands: list[Candidate], i: int, o: ArrowOverride) -> None:
        """cands[i]'s energy and broken shape constraints (once): a kink, too little turning, a detour, a loop
        crossing itself, a C bulging away from its bow. Computed for SHAPE_BATCH candidates at a time (curve_shapes)."""
        if cands[i].energy is not None:
            return
        batch = [c for c in cands[i:i + SHAPE_BATCH] if c.energy is None]
        ctl = [controls(c.tail, c.t0, c.end, c.t1, c.h0, c.h1) for c in batch]
        stats = curve_shapes([c.tail for c in batch], [x[0] for x in ctl], [x[1] for x in ctl], [c.end for c in batch],
                        PLAN_SAMPLES)
        for c, (c1, c2), st in zip(batch, ctl, stats):
            self._shape_cost(c, c1, c2, st, o)

    def _shape_cost(self, c: Candidate, c1: Point, c2: Point, st: tuple, o: ArrowOverride) -> None:
        L = self.preset.lengths.bond_length
        tight, total, energy, loops, long, curl = st
        c.energy = 0.0 if c.canonical else W_ENERGY * energy
        chord = length(sub(c.end, c.tail))
        broken = loops
        if o.bulge is None and chord >= L:  # a loop is a curve on a chord under a bond (ChemDraw's bend tighter)
            broken += (tight < TANGENT_MIN_RADIUS * L) + (total < TANGENT_MIN_TURN) + (long > TANGENT_MAX_LENGTH * chord)
        elif o.bulge is None:  # a loop: no sharper than half ChemDraw's, and no curl past its turning
            broken += tight < LOOP_MIN_RADIUS * chord
        c.hard = W_CLEAR * broken + (0.0 if c.hook else W_OVERTURN * max(0.0, curl - LOOP_TURN))  # a hook may pass through and back
        if chord >= L:
            c.hard += min(W_LENGTH * (long - chord) / L, LENGTH_CAP)
        n = perp(unit(sub(c.end, c.tail)))
        s0, s1 = dot(sub(c1, c.tail), n), dot(sub(c2, c.tail), n)
        if s0 * s1 >= 0 and (s0 + s1) * dot(c.bow, n) < 0:
            c.hard += W_SIDE  # a C bulging away from its bow: a flip the side cost didn't count

    def settle(self, c: Candidate, step: int, index: int, arr: CurvedArrow, o: ArrowOverride, name: str, meet) -> None:
        """Draw candidate c and add its broken drawing constraints (once): a head that doesn't aim, a stroke its head
        hides or leaves again, an unstable fishhook barb, a meeting fishhook bowing away from the plus sign's side; and
        W_CROSS per bond line its stroke passes through (MechArrow.crosses)."""
        if c.arrow is not None:
            return
        P = self.preset
        ca, r = P.curved_arrow, P.lone_pair.dot_radius
        tkind, tdata = self.target(arr)
        c1, c2 = controls(c.tail, c.t0, c.end, c.t1, c.h0, c.h1)
        g = curved_arrow(c.tail, c1, c2, c.end, arr.type, P, name, arr.color)
        hit = (tdata.species, tdata.idx) if tkind == "atom" and tdata.idx >= 0 else None
        a = MechArrow(step, index, arr, c.tail, c1, c2, c.end, g, g.children[0].head_leaves()[0].points, arr.source.kind,
                      c.target, hit, c.dots)
        a.tangent = not c.canonical
        a.square = c.ds.direction if arr.source.kind == "lp" and c.ds is not None else None
        a.exit_dir = c.sq
        a.crosses = c.crosses
        c.arrow = a
        broken = (not aims(a, r)) + (stroke_shown(a) < MIN_STROKE * ca.head_length) + (head_spill(a) > ca.stroke_width)
        if c.crosses:  # per bond line it passes through: W_CROSS its target's, W_CROSS_OTHER another's (its own: tails)
            stroke = segments(a.polyline(PLAN_SAMPLES))
            sp = self.atoms[next(iter(arr.source.atoms))].species
            src = [self.atoms[m].p for m in arr.source.atoms] if arr.source.kind == "bond" else []
            dst = [self.atoms[m].p for m in arr.target.atoms]
            for p, q, _, _ in self.parts.get(sp, Parts()).bonds:
                if allowed_crossing(a, p, q) and any(segments_cross(x, y, p, q) for x, y in stroke):
                    kind = next((k for k, e in (("own", src), ("target", dst)) if len(e) == 2 and _on_bond(p, q, *e)), "")
                    c.hard += W_CROSS if kind == "target" else 0.0 if kind == "own" else W_CROSS_OTHER
        if arr.type == "fishhook" and not tangent_barb_stable(a):
            broken += 1
        if meet is not None and not a.s_shape and dot(sub(c1, c.tail), meet[1] if dot(meet[1], c.bow) >= 0 else mul(meet[1], -1)) < 0:
            broken += 1  # a meeting C bows to the side they share; an S lands from it
        c.hard += W_CLEAR * broken

    def meeting(self, arr: CurvedArrow) -> tuple[frozenset, Point] | None:
        """For an arrow aimed at a plus sign between two unbonded atoms (fishhooks meeting
        there): its key and the unit normal of the a -> b line (a, b in map order), so arrows
        meeting there share a side. Without a plus sign they meet at the midpoint, from either side."""
        kind, ref = self.target(arr)
        if kind != "atom" or ref.idx != -1 or not ref.box:
            return None
        a, b = (self.atoms[m] for m in sorted(arr.target.atoms))
        return frozenset(arr.target.atoms), perp(unit(sub(b.p, a.p)))

    def bond_normal(self, src, bow: Point | None = None) -> Point:
        """Unit normal of a source bond, oriented the same way for every arrow from it (or
        toward `bow`)."""
        lo, hi = sorted(src.atoms)
        n = perp(unit(sub(self.atoms[hi].p, self.atoms[lo].p)))
        return n if bow is None or dot(n, bow) >= 0 else mul(n, -1)

    def pi_side(self, src, s0: Point) -> Point | None:
        """For a bond source drawn as an offset double bond: the unit normal toward its second
        line (the π bond, not joined to the other bonds), else None. Its arrows start there
        (user review 2026-12-10: m7_propagation's styrene, phenoxy's ring C=C)."""
        if src.kind != "bond":
            return None
        gap = self.preset.curved_arrow.bond_tail_gap
        lo, hi = sorted(src.atoms)
        u = unit(sub(self.atoms[hi].p, self.atoms[lo].p))
        nb = perp(u)
        lines = [dot(sub(mul(add(a, b), 0.5), s0), nb) for a, b, _, _ in self.parts.get(self.atoms[lo].species, Parts()).bonds
                 if length(sub(b, a)) > 1e-9 and abs(dot(unit(sub(b, a)), u)) > 0.999
                 and min(dot(sub(a, s0), u), dot(sub(b, s0), u)) < 0 < max(dot(sub(a, s0), u), dot(sub(b, s0), u))]
        off = [v for v in lines if 0.5 * gap < abs(v) < 2 * gap]
        if not any(abs(v) < 0.1 * gap for v in lines) or not off or min(off) < 0 < max(off):
            return None  # not an offset double bond (single, centered, triple)
        return nb if off[0] > 0 else mul(nb, -1)

    def bond_tail(self, src, s0: Point, bow: Point, p_anchor: Point, same: bool) -> Point:
        """A bond tail: bond_tail_gap off the axis on the bow side, or that far beyond the bond's
        second line when an offset double bond draws it on that side (inside a ring). `same`
        (the bond's earlier arrow left from this side): also bond_tail_gap along the bond,
        toward the target, so the two tails don't meet."""
        gap = self.preset.curved_arrow.bond_tail_gap
        lo, hi = sorted(src.atoms)
        u = unit(sub(self.atoms[hi].p, self.atoms[lo].p))
        nb = perp(u)
        nb = nb if dot(nb, bow) >= 0 else mul(nb, -1)
        sp = self.atoms[lo].species
        lines = [dot(sub(mul(add(a, b), 0.5), s0), nb) for a, b, _, _ in self.parts.get(sp, Parts()).bonds
                 if length(sub(b, a)) > 1e-9 and abs(dot(unit(sub(b, a)), u)) > 0.999
                 and min(dot(sub(a, s0), u), dot(sub(b, s0), u)) < 0 < max(dot(sub(a, s0), u), dot(sub(b, s0), u))]
        on_axis = any(abs(v) < 0.1 * gap for v in lines)  # an offset double bond (a centered one keeps the gap)
        inner = max([v for v in lines if 0.5 * gap < v < 2 * gap], default=0.0) if on_axis else 0.0
        tail = add(s0, mul(nb, inner + gap))
        if same:
            tail = add(tail, mul(u, gap if dot(u, sub(p_anchor, s0)) >= 0 else -gap))
        return tail


def _dirn(u: Point, n: Point, deg: float) -> Point:
    """The unit direction `deg` from u toward n (u, n orthonormal)."""
    t = math.radians(deg)
    return add(mul(u, math.cos(t)), mul(n, math.sin(t)))


def _on_bond(p: Point, q: Point, a: Point, b: Point) -> bool:
    """Whether segment pq is a line of bond a-b: parallel to it, within 0.3 of its length of its axis."""
    u, L = unit(sub(b, a)), length(sub(b, a))
    return length(sub(q, p)) > 1e-9 and abs(dot(unit(sub(q, p)), u)) > 0.999 and abs(dot(sub(p, a), perp(u))) < 0.3 * L


def _swept_through(ua: Point, ub: Point, t: Point, w: Point) -> bool:
    """Whether w lies strictly inside the turn from ua to ub that starts toward t."""
    def turn(x):  # degrees from ua toward t's side, 0..360
        a = math.degrees(math.atan2(ua[0] * x[1] - ua[1] * x[0], dot(ua, x)))
        return (a if s > 0 else -a) % 360.0
    s = 1.0 if ua[0] * t[1] - ua[1] * t[0] > 0 else -1.0
    return 1.0 < turn(w) < turn(ub) - 1.0


def _between(ua: Point, ub: Point, w: Point) -> bool:
    """Whether w points inside the angle (under 180°) between unit directions ua and ub."""
    def cross(x, y):
        return x[0] * y[1] - x[1] * y[0]
    return cross(ua, w) * cross(ua, ub) > 0 and cross(ub, w) * cross(ub, ua) > 0


def plan_step(step: int, arrows: list[CurvedArrow], overrides: list[ArrowOverride], preset: Preset,
              atoms: dict[int, AtomRef], bonds: set[frozenset], centroids: dict[str, Point],
              parts: dict[str, Parts] | None = None, pluses: list[tuple] | None = None,
              offset: int = 0) -> list[MechArrow]:
    """Each arrow is planned in turn against the ones before it; every combination of default
    or flipped bows is tried (an arrow with a `bow` override leaves toward that side in both), and the cheapest
    plan wins (Planner.plan). So an early arrow gives way when its choice would force a later one into a bond
    (fishhooks meeting at a plus sign on one side, a bond's second arrow). If overrides leave no plan that keeps
    the plus sign's shared side, that rule is dropped. `offset` numbers the arrows from there (a resonance step's
    later lists). A step planned before on the same drawing, perhaps moved, comes from _STEP_CACHE."""
    origin = atoms[min(atoms)].p if atoms else (0.0, 0.0)
    key = _step_key(step, arrows, overrides, preset, atoms, bonds, centroids, parts or {}, pluses or [], offset, origin)
    if key in _STEP_CACHE:  # the same step on the same drawing, perhaps moved (a bracket's layout passes)
        then, planned = _STEP_CACHE[key]
        out = copy.deepcopy(planned)
        for a, spec in zip(out, arrows):
            a.spec = spec
            a.translate(origin[0] - then[0], origin[1] - then[1])
        return out
    best = None

    def search(pl: Planner, k: int, out: list, total: float) -> None:
        """Depth first over the flips in itertools.product order, so arrows share their planned
        prefix and the first plan among ties still wins. Scores never go negative, so a prefix
        already no better than the best can't lead to a better plan."""
        nonlocal best
        if best is not None and total >= best[0]:
            return
        if k == len(arrows):
            best = (total, out)
            return
        for flip in (False, True):
            saved = (dict(pl.bond_sides), set(pl.used_sets), dict(pl.meet_sides), len(pl.done))
            r = pl.plan(step, offset + k, arrows[k], overrides[k], f"curved-arrow-step-{step}-{offset + k}", flip)
            if r is not None:
                search(pl, k + 1, out + [r[0]], total + r[1])
            pl.bond_sides, pl.used_sets, pl.meet_sides = saved[:3]
            del pl.done[saved[3]:]

    for strict in (True, False):  # bow overrides may leave no plan that keeps a plus sign's shared side
        if best is None:
            search(Planner(preset, atoms, bonds, centroids, parts, pluses, strict), 0, [], 0.0)
    if best is None:  # every plan ruled out: a `bow` override with no curve leaving toward its side
        bowed = [f"arrows[{offset + k}] bow: {o.bow}" for k, o in enumerate(overrides) if o.bow is not None]
        raise ValueError(f"step {step}: no curve leaves toward {' / '.join(bowed) or 'its sides'}: a lone pair's or "
                         f"radical's arrow leaves within {TANGENT_OFF:g}° of square to its dots, and a bond's toward "
                         "its own side, so drop the override, or turn the species (orientation.rotate) to put the "
                         "tail on that side")
    for a, o in zip(best[1], overrides):
        a.shaped = o.approach is not None or o.bulge is not None
    if len(_STEP_CACHE) > 64:
        _STEP_CACHE.clear()
    _STEP_CACHE[key] = (origin, copy.deepcopy(best[1]))
    return best[1]


_STEP_CACHE: dict = {}  # plan_step's plans, by _step_key


def _step_key(step, arrows, overrides, preset, atoms, bonds, centroids, parts, pluses, offset, o: Point) -> tuple:
    """Everything plan_step reads, its coordinates relative to `o`, so a translated drawing hits the cache."""
    def pt(p):
        return (round(p[0] - o[0], 6), round(p[1] - o[1], 6))

    def bx(b):
        return None if b is None else (*pt(b[:2]), *pt(b[2:]))

    def dots(ds):
        return tuple((d.atom, d.kind, pt(d.center), d.direction, d.side, tuple(pt(q) for q in d.dots)) for d in ds)
    return (step, offset, preset.name, repr(arrows), repr(overrides), frozenset(bonds),
            tuple((m, a.species, a.idx, pt(a.p), bx(a.box), dots(a.dots)) for m, a in sorted(atoms.items())),
            tuple((n, pt(c)) for n, c in sorted(centroids.items())),
            tuple((n, q.reaction_arrow, q.mol.name if q.mol is not None else None,
                   tuple((pt(a), pt(b), hw, src) for a, b, hw, src in q.bonds),
                   tuple((bx(b), t, src) for b, t, src in q.labels),
                   tuple((pt(a), pt(b), hw, src) for a, b, hw, src in q.charges),
                   tuple((pt(c.center), c.r, c.source, k) for c, k in q.dots))
                  for n, q in sorted(parts.items())),
            tuple(bx(b) for b in pluses))
