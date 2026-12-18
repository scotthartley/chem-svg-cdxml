"""Scheme layout (design.md §10 M2, style-spec.md §3): one row of species, plus signs, reaction
arrows with conditions, and compound numbers.

Rules (values are presets' `scheme:` keys: round placement defaults chosen from
scheme_basic_x* and scheme_multi_x*, user decision 2026-10-24):
- Vertical: if every structure in the row has a ring, the ring nearest each structure's ink
  center is centered on the arrow axis (center_above_axis, 0 by default); otherwise the ink
  centers are. A structure whose rings straddle its ink center (stacked rings: the nearest ring
  on the other side less than 1 / row.RING_STRADDLE = 2.5 times as far as the nearest ring, a tie
  included) puts its ink center there instead (unmeasured rule, user decision 2026-12-07). The
  plus sign's ink center sits there too. Resonance rows and catalytic cycles (cycle.py) use the
  same rule (row.anchor_y).
- Horizontal: structure ink -> plus ink plus_gap; structure ink -> arrow tail and head -> next
  structure ink arrow_gap. A mechanism step's '+' that fishhooks meet at (between(a, b) with a
  and b on either side of it) gets meeting_plus_gap instead, so their short arrows fit (user
  decision 2026-11-30).
- Conditions: above, stacked upward with the last baseline conditions_above_baseline above
  the axis; below, stacked downward from conditions_below_baseline. Line pitch from
  richtext.line_pitch. Centered on tail -> notch; stages (numbered) left-justified with their
  ink at tail + multistep_indent, the first ⌈n/2⌉ above and the rest below.
- Arrow length = max(arrow_min_length, widest line + 2 conditions_pad + head_inset), or for
  stages max(min, indent + widest + pad + head_inset).
- Conditions wider than the row wrap (style-spec.md Open 13, user decision 2026-12-01;
  _condition_limits, _wrapped, richtext.wrap): a step (with what must stay on its row) that
  doesn't fit beside its row's opening reactants, or on a row of its own, wraps each line that
  needs more than the arrow length that would fit; at the line pitch above, each line centered
  (a stage's later lines left-justified at its text after "1. "). If a piece that can't break is
  still too wide: an error naming the step and the layout.width it needs.
- Equilibrium arrows (a step's arrow_type, arrows.equilibrium_arrow): the same rules, with the
  above/below baselines measured from the outer shafts (equilibrium.shaft_spacing / 2 off the
  axis), the conditions centered on the arrow, and a head_inset at each end in the length
  (unmeasured rules, style-spec.md §3.6). Heads: spec arrow_head, else the preset's default.
- Retrosynthetic and no-reaction arrows (arrows.retro_arrow, no_reaction_arrow; style-spec.md §3.8):
  the same rules, the conditions centered on tail -> notch (a retro arrow's notch: its arms' back
  ends, arm_reach behind the tip), the baselines measured from a retro arrow's outer shafts, and
  from a no-reaction arrow's mark (its ink reach less half a shaft: the same visible gap as from a
  shaft), so they clear it (unmeasured rules, arrows.shaft_offset).
- Compound numbers: bold, ink-centered under each structure, on one baseline: the tallest
  number's ink top is number_gap below the lowest structure ink in the row. A caption (C18) follows
  its number, a line each, ink-centered and stacked at line_pitch; without a number its first line
  takes the number's baseline (placed.Tag; unmeasured rule, user decision 2026-12-17).

M3 mechanisms: the electron bookkeeping (electrons.check_spec) decides which atoms show their
lone pairs (electrons.lone_pair_atoms); the species are drawn with those dots, so the gaps
above count them. After placement, each step's curved arrows are laid out on its reactants
(mechanism.plan_step).

Groups (editor layers): species-<name> (with -bonds, -labels, -charges, -lone-pairs,
-radicals), plus-<i>, arrow-step-<n>, conditions-step-<n> (with -above / -below), numbers (with
number-<name>), captions (with caption-<name>), curved-arrows-step-<n> (with curved-arrow-step-<n>-<index>).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

from . import electrons, richtext
from .arrows import conditions_mid, head_room, resonance_arrow, shaft_offset, step_arrow
from .brackets import bracket_pair, bracket_ys
from .chem import Molecule
from .decorations import subscript_runs
from .dots import SIDES, DotSet
from .geometry import Point, add, dot, shift_box, sub, union_box, unit
from .mechanism import AtomRef, MechArrow, plan_step
from .parts import Parts, arrow_parts, bracket_end_parts, species_parts
from .placed import Placed, Tag, add_loop, make_tag, place, tag_groups
from .preset import Preset, load_preset
from . import row as row_rules
from .row import axis_dy, face_plus_width, place_tags
from .scene import Group, TextRun
from .spec import ArrowSet, ResonanceStep, Spec
from .species import scheme_molecules


@dataclass
class StepLayout:
    n: int
    tail: Point
    head: Point
    above: list[richtext.Line]
    below: list[richtext.Line]
    staged: bool
    row: int = 0
    group: Group | None = None  # arrow-step-<n>
    kind: str = "forward"  # spec arrow_type
    variant: str | None = None  # head variant (spec arrow_head; None: the preset's default)
    over: list[str] = field(default_factory=list)  # reactants drawn above the arrow

    def translate(self, dx: float, dy: float) -> None:
        """Move the arrow (its group) and its ends. Its conditions move with their own group
        (conditions-step-<n>, an item of the row); the lines read their position from their runs."""
        self.group.translate(dx, dy)
        self.tail, self.head = add(self.tail, (dx, dy)), add(self.head, (dx, dy))

    def shaft_offset(self, preset: Preset) -> float:
        """How far off the axis the conditions' baselines are measured from (arrows.shaft_offset)."""
        return shaft_offset(self.kind, preset, self.variant)

    def mid_x(self, preset: Preset) -> float:
        """x the conditions (and reactants drawn above the arrow) are centered on."""
        return conditions_mid(self.tail, self.head, preset, self.kind, self.variant)


@dataclass
class ResonanceArrow:
    """A double-headed arrow between two contributors: its tips and its group
    (resonance-arrow-step-<n>-<k>)."""
    tail: Point
    head: Point
    group: Group

    def translate(self, dx: float, dy: float) -> None:
        self.group.translate(dx, dy)
        self.tail, self.head = add(self.tail, (dx, dy)), add(self.head, (dx, dy))


@dataclass
class ResonanceLayout:
    n: int
    contributors: list[str]
    row: int
    bar_x: tuple[float, float]  # stroke centers of the opening and closing brackets' bars
    bar_y: tuple[float, float] = (0.0, 0.0)  # their lips' stroke centers (top, bottom); set with the brackets
    arrows: list[ResonanceArrow] = field(default_factory=list)  # each an item of the row on its own
    group: Group | None = None  # bracket-step-<n>: its children -left and -right, in that order (brackets.bracket_pair)

    def translate(self, dx: float, dy: float) -> None:
        """Move the brackets (the group) and their bars and lips. Its arrows move on their own:
        they are items of the row, between the contributors."""
        self.group.translate(dx, dy)
        self.bar_x = (self.bar_x[0] + dx, self.bar_x[1] + dx)
        self.bar_y = (self.bar_y[0] + dy, self.bar_y[1] + dy)


@dataclass
class Unit:
    """An unbreakable piece of a row: the opening reactants, or a step's arrow with its
    conditions and products (a resonance bracket that follows included), plus the next step's
    extra reactants."""
    kind: str  # "reactants" | "step" | "products" (a mechanism step's products, which may start a row)
    step: int  # the step whose arrow leads it (reactants: the step they start, 0 for a bracket)
    row: int
    x0: float  # cursor before the unit (its leading gap starts here)
    lead: float  # leading gap, dropped when the unit starts a row
    x1: float = 0.0  # cursor after its last ink
    new_row: bool = False
    glue: bool = False  # stays on the row of the unit before it (a mechanism step's arrow)
    species: list[str] = field(default_factory=list)
    over: list[str] = field(default_factory=list)  # reactants drawn above a mechanism step's arrow
    pluses: list[TextRun] = field(default_factory=list)
    items: list = field(default_factory=list)  # in drawing order: Row.items

    @property
    def bracket(self) -> bool:
        return any(isinstance(it, ResonanceLayout) for it in self.items)


@dataclass
class Row:
    """A finished row: its group (row-<k>) and its items, each moving its own group and records
    together (translate): Placed, StepLayout, ResonanceArrow, ResonanceLayout, MechArrow, and plain
    groups (a plus, a coefficient, a step's conditions, the numbers). Every leaf of the row's group
    belongs to exactly one item."""
    group: Group
    items: list

    def translate(self, dx: float, dy: float) -> None:
        for it in self.items:
            it.translate(dx, dy)


def _group(item) -> Group:
    """A row item's group (a plain group is its own)."""
    return item if isinstance(item, Group) else item.group


@dataclass
class SchemeLayout:
    root: Group
    preset: Preset
    species: dict[str, Placed] = field(default_factory=dict)
    steps: list[StepLayout] = field(default_factory=list)
    resonance: list[ResonanceLayout] = field(default_factory=list)
    pluses: list[TextRun] = field(default_factory=list)
    numbers: dict[str, Tag] = field(default_factory=dict)  # the text under each species: number, caption
    coefficients: list[richtext.Line] = field(default_factory=list)  # step reactants' coefficients (n), as placed
    curved: list[MechArrow] = field(default_factory=list)
    checks: list[electrons.StepCheck] = field(default_factory=list)
    rows: list[Row] = field(default_factory=list)
    row_labels: dict[int, richtext.Block] = field(default_factory=dict)  # row index -> its label's lines (C19)

    @property
    def width(self) -> float:
        b = self.root.bbox()
        return b[2] - b[0]


def _line_need(ln: richtext.Line, staged: bool, preset: Preset) -> float:
    """The tail -> notch length a conditions line needs (module docstring)."""
    s = preset.scheme
    if staged:  # origin at tail + indent - its ink offset (a wrapped stage's later line: + its hang)
        return s.multistep_indent + (-ln.ink()[0] if ln.hang is None else ln.hang) + ln.advance + s.conditions_pad
    return ln.advance + 2 * s.conditions_pad


def _wrapped(text: str, staged: bool, preset: Preset, src: str, limit: float | None) -> list[richtext.Line]:
    """One conditions string as laid-out lines: one line, or, if it needs more than `limit`
    (tail -> notch), wrapped (richtext.wrap). A stage's later lines hang at its text, after
    "1. " (unmeasured rule, user decision 2026-12-01)."""
    size = preset.text.caption_size

    def line(t: str) -> richtext.Line:
        return richtext.layout_line(t, 0.0, 0.0, size, preset, src)

    one = line(text)
    if limit is None or _line_need(one, staged, preset) <= limit:
        return [one]
    m = re.match(r"\d+\. ", text) if staged else None
    prefix = m.group(0) if m else ""
    hang = line(prefix).advance - line(prefix).ink()[0] if prefix else None

    def laid(t: str, first: bool) -> richtext.Line:
        ln = line(prefix + t if first else t)
        if staged and not first:
            ln.hang = hang
        return ln

    pieces = richtext.wrap(text[len(prefix):], lambda t, first: _line_need(laid(t, first), staged, preset), limit)
    return [laid(t, k == 0) for k, t in enumerate(pieces)]


def _conditions(step_lines: tuple[list[str], list[str]], staged: bool, preset: Preset, n: int,
                limit: float | None = None):
    """Lay out above/below lines at x = 0 (left origin) relative to their own frame, each wrapped
    to `limit` (tail -> notch; None: never wrapped); returns (above, below, needed tail->notch length)."""
    src = f"conditions:{n}"
    above = [ln for t in step_lines[0] for ln in _wrapped(t, staged, preset, src, limit)]
    below = [ln for t in step_lines[1] for ln in _wrapped(t, staged, preset, src, limit)]
    lines = above + below
    if not lines:
        return above, below, 0.0
    return above, below, max(_line_need(ln, staged, preset) for ln in lines)


def _place_conditions(st: StepLayout, preset: Preset) -> None:
    """Stack the step's lines around the arrow (module docstring)."""
    s = preset.scheme
    size = preset.text.caption_size
    axis, off = st.tail[1], st.shaft_offset(preset)
    mid = st.mid_x(preset)

    def x_for(ln):
        if st.staged:
            return st.tail[0] + s.multistep_indent + (-ln.ink()[0] if ln.hang is None else ln.hang)
        return mid - ln.advance / 2

    base = axis - off - s.conditions_above_baseline
    for k in range(len(st.above) - 1, -1, -1):
        ln = st.above[k]
        if k < len(st.above) - 1:
            base -= richtext.line_pitch(ln, st.above[k + 1], size, preset)
        ln.shift(x_for(ln), base)
    base = axis + off + s.conditions_below_baseline
    for k, ln in enumerate(st.below):
        if k:
            base += richtext.line_pitch(st.below[k - 1], ln, size, preset)
        ln.shift(x_for(ln), base)


class RowPlacer:
    """One placement pass in row-local coordinates (each row's axis at y = 0, its first unit at
    x = 0): units in order, with a new row at each new_row step and before each step in
    `breaks`. `rings` (row -> every structure has a ring) picks the vertical anchor; None in
    the measuring pass, where only x matters. `limits` (step -> (the tail -> notch lengths its
    conditions may need, the row width)): steps whose conditions wrap (_condition_limits).

    The cursor is `x` on row `row`; each put_* method draws from it, adds its items to the
    current unit and moves it past their ink."""

    def __init__(self, spec: Spec, out: SchemeLayout, breaks: set[tuple[str, int]], rings: dict[int, bool] | None,
                 limits: dict[int, tuple[list[float | None], float]] | None = None):
        self.spec, self.out, self.breaks, self.rings, self.limits = spec, out, breaks, rings, limits
        self.preset = out.preset
        self.s = self.preset.scheme
        self.units: list[Unit] = []
        self.x, self.row = 0.0, 0

    def place(self) -> list[Unit]:
        spec, out, s = self.spec, self.out, self.s
        out.steps, out.pluses, out.resonance, out.coefficients = [], [], [], []
        after_bracket = False
        for i, st in enumerate(spec.steps, 1):
            if isinstance(st, ResonanceStep):
                if i == 1:
                    self.start("reactants", 0, 0.0)
                    self.put_bracket(1)
                    after_bracket = True
                continue  # otherwise drawn with the step before it
            # a mechanism step's arrow stays with its reactants (its curved arrows are drawn on them),
            # and the reactants it adds (or its `over`) sit above it
            over = spec.over_names(i)
            if i == 1 or st.new_row:
                self.start("reactants", i, 0.0, new_row=i > 1)
                self.put_species([n for n in st.sources if n not in over], st.coefficients, i)
            else:
                extra = [n for n in st.sources[spec.kept(i):] if n not in over]
                if extra:  # more reactants join the previous products: "+ X" (after a bracket, no plus)
                    kept = [n for n in st.sources[:spec.kept(i)] if n not in over]
                    if after_bracket:
                        self.x += s.plus_gap
                    else:
                        self.plus(self.gap_before(kept + extra, len(kept), i))
                    self.put_species(extra, st.coefficients, i, kept)
            self.start("step", i, s.arrow_gap, glue=bool(st.arrows))
            step = self.put_arrow(i, st, over)
            self.x = step.head[0]
            if st.arrows:
                self.start("products", i, s.arrow_gap)
            self.x += s.arrow_gap
            if i < len(spec.steps) and isinstance(spec.steps[i], ResonanceStep):
                self.put_bracket(i + 1)  # opens with the first product; the other drawn products follow the bracket ("+ HX")
                after_bracket = len(st.drawn_products) == 1
                if not after_bracket:
                    self.plus()
                    self.put_species(st.drawn_products[1:])
            else:
                self.put_species(st.drawn_products)
                after_bracket = False
        self.units[-1].x1 = self.x
        return self.units

    def start(self, kind: str, step: int, lead: float, new_row: bool = False, glue: bool = False) -> None:
        """A new unit from the cursor (a new row first if it starts one)."""
        if self.units:
            self.units[-1].x1 = self.x
            if new_row or (kind, step) in self.breaks:
                self.row += 1
                self.x = 0.0 if new_row else -lead  # a continuation row starts at 0 with its first ink
        self.units.append(Unit(kind, step, self.row, self.x, lead, new_row=new_row, glue=glue))

    def add_plus(self, px: float, axis_y: float) -> float:
        """A '+' with its ink left at px (row.plus), in the current unit; its ink right."""
        out = self.out
        run, right = row_rules.plus(px, axis_y, self.preset, len(out.pluses) + 1)
        out.pluses.append(run)
        self.units[-1].pluses.append(run)
        self.units[-1].items.append(Group(f"plus-{len(out.pluses)}", [run]))
        return right

    def plus(self, gap: float | None = None) -> None:
        gap = self.s.plus_gap if gap is None else gap
        self.x = self.add_plus(self.x + gap, 0.0) + gap

    def gap_before(self, names: list[str], k: int, step: int) -> float:
        """The gap on each side of the '+' before names[k] (a step's sources, in order)."""
        left, right = set(names[:k]), set(names[k:])
        meet = any(len(pair & left) == 1 and len(pair & right) == 1
                   for pair in _meeting_pairs(self.spec, self.out, step))
        return self.s.meeting_plus_gap if meet else self.s.plus_gap

    def put(self, nm: str, own: ArrowSet | None = None) -> None:
        """Species nm from x. A resonance contributor's own curved arrows (`own`, planned on it
        alone) count as its ink here, so the double-headed arrows and brackets clear them."""
        p = self.out.species[nm]
        use_rings = self.rings[self.row] if self.rings is not None else False
        p.translate(0.0, axis_dy(p, self.preset, use_rings))
        b = p.group.ink_bbox()
        if own is not None:
            b = union_box([b] + [a.group.ink_bbox() for a in curved_arrows(self.out, self.spec, own, [nm], [])])
        p.translate(self.x - b[0], 0.0)
        self.units[-1].items.append(p)
        self.units[-1].species.append(nm)
        self.x += b[2] - b[0]

    def coefficient(self, text: str, nm: str) -> None:
        """A reactant's coefficient (n) from x, its ink centered on the axis and coefficient_gap
        before the species (polymer_x1.0's n styrene; style-spec.md §17). Plain text is set like a
        polymer subscript (letters italic, digits regular: n, 2n); richtext markup is kept as written."""
        preset = self.preset
        parts = richtext.parse(text) if "*" in text or "\\" in text else subscript_runs(text)
        ln = richtext.layout_line(parts, 0.0, 0.0, preset.text.caption_size, preset, f"coefficient:{nm}")
        ink = ln.ink()
        ln.shift(self.x - ink[0], -self.s.center_above_axis - (ink[1] + ink[3]) / 2)
        self.out.coefficients.append(ln)
        self.units[-1].items.append(Group(f"coefficient-{nm}", ln.runs))
        self.x = ln.ink()[2] + preset.polymer.coefficient_gap

    def put_species(self, names: list[str], coefficients: dict | None = None, step: int = 0,
                    before: list[str] = ()) -> None:
        """names from x, '+' between them; `before`: the step's sources already drawn."""
        order = list(before) + list(names)
        for k, nm in enumerate(names):
            if k:
                self.plus(self.gap_before(order, len(before) + k, step))
            if nm in (coefficients or {}):
                self.coefficient(str(coefficients[nm]), nm)
            self.put(nm)

    def put_bracket(self, n: int) -> None:
        """Step n's contributors from x (the opening bracket's ink left); the brackets' heights
        come after the curved arrows (_finish_row)."""
        spec, preset = self.spec, self.preset
        st, r, b = spec.steps[n - 1], preset.resonance, preset.bracket
        left = self.x + b.stroke_width / 2
        self.x = left + b.gap_x
        res = ResonanceLayout(n, list(st.resonance), self.row, (left, 0.0))
        own = {a.contributor: a for a in spec.arrow_sets() if a.step == n}
        for k, nm in enumerate(st.resonance):
            if k:
                tail = (self.x + r.arrow_gap, 0.0)
                head = (tail[0] + r.arrow_length, 0.0)
                arrow = ResonanceArrow(tail, head, resonance_arrow(tail, head, preset, f"resonance-arrow-step-{n}-{k}",
                                                                   spec.arrow_head))
                res.arrows.append(arrow)
                self.units[-1].items.append(arrow)
                self.x = head[0] + r.arrow_gap
            self.put(nm, own.get(k))
        res.bar_x = (left, self.x + b.gap_x)
        self.x = res.bar_x[1] + b.stroke_width / 2
        res.group = Group(f"bracket-step-{n}")
        self.units[-1].items.append(res)
        self.out.resonance.append(res)

    def put_arrow(self, i: int, st, over: list[str]) -> StepLayout:
        """Step i's arrow from x with its conditions (wrapped to the first of its `limits` they
        fit), and the reactants it carries above it (`over`)."""
        out, preset, s = self.out, self.preset, self.s
        staged = bool(st.stages)
        inset = head_room(st.arrow_type, preset, self.spec.arrow_head)
        floor = s.arrow_min_length - inset  # what the arrow needs without its conditions
        boxes = [out.species[n].group.ink_bbox() for n in over]
        if over:
            plus_w = face_plus_width(preset)
            floor = max(floor, sum(b[2] - b[0] for b in boxes) + (len(over) - 1) * (2 * s.plus_gap + plus_w)
                        + 2 * s.conditions_pad)
        tries, width = (self.limits or {}).get(i, ([None], 0.0))
        for limit in tries:  # the first the step fits once its conditions wrap (_condition_limits)
            above, below, need = _conditions(st.lines(), staged, preset, i, limit)
            if limit is None or max(need, floor) <= limit + 1e-9:
                break
        if limit is not None and need > limit + 1e-9 and floor <= limit:
            widest = max(above + below, key=lambda ln: _line_need(ln, staged, preset))
            raise ValueError(f"layout: step {i}: its conditions can't wrap narrower than {widest.text!r} "
                             f"(lines break after ', ' or '; ', then at spaces, never inside a formula or an "
                             f"italic run); the step needs layout.width {width + need - limit:.1f} pt, more than "
                             f"{width:g} pt: set layout.width to at least that, or shorten the conditions")
        need = max(need, floor)
        length = max(s.arrow_min_length, need + inset)
        tail = (self.x + s.arrow_gap, 0.0)
        head = (tail[0] + length, 0.0)
        g = step_arrow(st.arrow_type, tail, head, preset, f"arrow-step-{i}", self.spec.arrow_head)
        step = StepLayout(i, tail, head, above, below, staged, self.row, g, st.arrow_type, self.spec.arrow_head,
                          list(over))
        _place_conditions(step, preset)
        out.steps.append(step)
        self.units[-1].items.append(step)
        sides = [Group(f"conditions-step-{i}-{side}", [r for ln in lines for r in ln.runs])
                 for side, lines in (("above", above), ("below", below)) if lines]
        if sides:
            self.units[-1].items.append(Group(f"conditions-step-{i}", sides))
        if over:
            self.put_over(over, step)
        return step

    def put_over(self, names: list[str], st: StepLayout) -> None:
        """Reactants a mechanism step adds, side by side (with '+') above its arrow: centered on
        tail -> notch, their ink bottom conditions_above_baseline above the arrow or above its
        conditions (unmeasured rule, style-spec.md §4.3)."""
        out, preset, s = self.out, self.preset, self.s
        top = min([ln.ink()[1] for ln in st.above] + [-st.shaft_offset(preset)])
        base = top - s.conditions_above_baseline
        boxes = [out.species[n].group.ink_bbox() for n in names]
        width = sum(b[2] - b[0] for b in boxes) + (len(names) - 1) * (2 * s.plus_gap + face_plus_width(preset))
        cx = st.mid_x(preset) - width / 2
        mid_y = base - max(b[3] - b[1] for b in boxes) / 2
        for k, (n, b) in enumerate(zip(names, boxes)):
            if k:
                cx = self.add_plus(cx + s.plus_gap, mid_y + s.center_above_axis) + s.plus_gap
            p = out.species[n]
            p.translate(cx - b[0], base - b[3])
            self.units[-1].items.append(p)
            self.units[-1].over.append(n)
            cx += b[2] - b[0]


def _blocks(units: list[Unit]) -> list[list[Unit]]:
    """Units that stay together on a row: each unit with the glued units after it."""
    blocks: list[list[Unit]] = []
    for u in units:
        if u.glue and blocks:
            blocks[-1].append(u)
        else:
            blocks.append([u])
    return blocks


def _condition_limits(units: list[Unit], out: SchemeLayout, width: float) -> dict[int, tuple[list[float | None], float]]:
    """Steps whose conditions must wrap (style-spec.md §3.4, Open 13; user decision 2026-12-01):
    step -> (the tail -> notch lengths its conditions may need, in order of preference, and
    `width`; None: unwrapped). A block (_blocks) that follows a row's opening reactants and doesn't
    fit beside them first tries to wrap its conditions so that it does (reactants don't sit alone on
    a row); a block wider than `width` on a row of its own then wraps so that it fits there. A
    block shrinks by its excess if its arrow does, so the conditions get the arrow's length minus
    the excess minus the heads' insets."""
    preset = out.preset
    limits = {}
    blocks = _blocks(units)
    for k, b in enumerate(blocks):
        steps = [u.step for u in b if u.kind == "step"]
        if not steps:
            continue
        alone = b[-1].x1 - (b[0].x0 + b[0].lead) - width
        prev = blocks[k - 1][0] if k else None
        opening = prev is not None and prev.kind == "reactants" and (prev is units[0] or prev.new_row)
        beside = b[-1].x1 - (prev.x0 + prev.lead) - width if opening else 0.0
        if alone <= 1e-9 and beside <= 1e-9:
            continue
        st = next(sl for sl in out.steps if sl.n == steps[0])
        room = st.head[0] - st.tail[0] - head_room(st.kind, preset, st.variant)
        limits[st.n] = (([room - beside] if beside > 1e-9 else []) + [room - alone if alone > 1e-9 else None], width)
    return limits


def _breaks(units: list[Unit], width: float) -> set[tuple[str, int]]:
    """Units that start a continuation row, as (kind, step): greedy, each row as full as
    `width` allows. A glued unit (a mechanism step's arrow) never starts a row."""
    blocks = _blocks(units)
    out: set[tuple[str, int]] = set()
    start = units[0]
    for b in blocks:
        first, last = b[0], b[-1]
        if first.new_row or first is units[0]:
            start = first
        elif last.x1 - (start.x0 + start.lead) > width + 1e-9:
            out.add((first.kind, first.step))
            start = first
        if first is start and last.x1 - (first.x0 + first.lead) > width + 1e-9:
            what = ("the resonance bracket of step 1" if first.kind == "reactants" and first.step == 0 else
                    f"the reactants of step {first.step}" if first.kind == "reactants" else
                    f"the products of step {first.step}" if first.kind == "products" else
                    f"step {first.step} (its arrow, conditions and products)")
            if len(b) > 1 or first.bracket:
                what += " with what must stay on its row (a bracket, a mechanism step's arrow)"
            raise ValueError(f"layout: {what} is "
                             f"{last.x1 - first.x0 - first.lead:.1f} pt wide, more than layout.width {width:g} pt, and a row "
                             "breaks only between steps; set a larger layout.width")
    return out


def build_scheme(spec: Spec, base_dir: Path, name: str = "scheme") -> SchemeLayout:
    preset = load_preset(spec.preset)
    s = preset.scheme
    mols = scheme_molecules(spec, base_dir)
    out = SchemeLayout(Group(name), preset)
    out.checks = electrons.check_spec(spec, base_dir)
    show = electrons.lone_pair_atoms(spec, out.checks)
    tails = tail_directions(spec, mols)
    for n, mol in mols.items():
        out.species[n] = place(n, mol, preset, show[n], tails[n])
        add_loop(out.species[n], spec, preset)

    # pass 1 measures the units on unbroken rows; pass 2 places them on the wrapped rows
    labels = _row_label_blocks(spec, preset)
    margin = _row_label_margin(labels, preset)
    width = (spec.layout.width or s.wrap_width) - margin  # the labels' margin is part of the width
    units = RowPlacer(spec, out, set(), None).place()
    limits = _condition_limits(units, out, width)
    if limits:
        units = RowPlacer(spec, out, set(), None, limits).place()
    breaks = _breaks(units, width)
    units = RowPlacer(spec, out, breaks, None, limits).place()
    rows: dict[int, list[str]] = {}
    for u in units:
        rows.setdefault(u.row, []).extend(u.species)
    rings = {r: all(out.species[n].ring_centers for n in names) for r, names in rows.items()}
    for u in units:
        rows[u.row].extend(u.over)
    units = RowPlacer(spec, out, breaks, rings, limits).place()

    out.rows = [_finish_row(spec, out, [u for u in units if u.row == r], r, len(rows)) for r in sorted(rows)]
    if labels:
        _place_row_labels(out, labels, {u.step: u.row for u in units if u.kind == "reactants"}, margin)
    if len(out.rows) == 1:
        out.root.children = out.rows[0].group.children
        return out
    bottom = out.rows[0].group.ink_bbox()[3]
    for row in out.rows[1:]:  # rows stacked with row_gap between their full ink
        b = row.group.ink_bbox()
        dy = bottom + s.row_gap - b[1]
        row.translate(0.0, dy)
        bottom = b[3] + dy
    out.root.children = [row.group for row in out.rows]
    return out


# Row labels (C19; unmeasured rules, user decision 2026-12-17): a label block (regular, caption size, richtext;
# a list stacks its lines at line_pitch, left-aligned) left of its row, the blocks left-aligned in one margin
# that ends arrow_gap before the rows' leftmost ink, the block's ink center on the row's axis where a '+' has
# its (center_above_axis). The first line's baseline on the axis (release-1.1.md's first plan) sat visibly high.


def _row_label_blocks(spec: Spec, preset: Preset) -> dict[int, richtext.Block]:
    """Step number -> its row label's lines, laid out with the first baseline at y = 0 and origins at x = 0."""
    size = preset.text.caption_size
    return {i: richtext.layout_block(st.label_lines, 0.0, 0.0, size, preset, source=f"label:step {i}")
            for i, st in enumerate(spec.steps or [], 1) if getattr(st, "label", None) is not None}


def _row_label_margin(labels: dict[int, richtext.Block], preset: Preset) -> float:
    """The width row labels take left of the rows: the widest block, and arrow_gap to the rows."""
    if not labels:
        return 0.0
    return max(ls.ink()[2] - ls.ink()[0] for ls in labels.values()) + preset.scheme.arrow_gap


def _place_row_labels(out: SchemeLayout, labels: dict[int, richtext.Block], row_of: dict[int, int],
                      margin: float) -> None:
    """Put each label left of its row (ink-centered on its axis as a '+'), in the row's group (row-label-<r>), before the rows
    are stacked: the row's axis is still y = 0."""
    preset = out.preset
    left = min(row.group.ink_bbox()[0] for row in out.rows) - margin
    for step, lines in labels.items():
        r = row_of[step]
        box = lines.ink()
        lines.shift(left - box[0], -preset.scheme.center_above_axis - (box[1] + box[3]) / 2)
        out.row_labels[r] = lines
        g = lines.group(f"row-label-{r + 1}")
        out.rows[r].items.append(g)
        out.rows[r].group.children.append(g)


def _finish_row(spec: Spec, out: SchemeLayout, units: list[Unit], r: int, nrows: int) -> Row:
    """Curved arrows (on the arrow sets whose species are in this row: a step's reactants can
    end the row above its arrow), brackets and compound numbers of row r: the row, its items
    in one group."""
    preset = out.preset
    names = [n for u in units for n in u.species + u.over]
    pluses = [p for u in units for p in u.pluses]
    items = [it for u in units for it in u.items]
    obstacles = {it.group.id: arrow_parts(it.group) for it in items if isinstance(it, (StepLayout, ResonanceArrow))}
    curved: dict[int, list[MechArrow]] = {}
    asets = [aset for aset in spec.arrow_sets() if aset.sources[0] in names]
    here = [x for x in out.resonance if x.row == r]
    res_steps = {x.n for x in here}
    for aset in asets:  # a resonance step's arrows first: they size its brackets, which the next step's arrows avoid
        if aset.step in res_steps:
            curved.setdefault(aset.step, []).extend(curved_arrows(out, spec, aset, names, pluses, obstacles))
    for res in here:
        box = union_box([out.species[n].group.ink_bbox() for n in res.contributors]
                        + [a.group.ink_bbox() for a in curved.get(res.n, [])])
        res.group.children = list(bracket_pair((res.bar_x[0] + preset.bracket.gap_x, box[1],
                                                res.bar_x[1] - preset.bracket.gap_x, box[3]),
                                               preset, f"bracket-step-{res.n}"))
        res.bar_y = bracket_ys(box, preset)
    for aset in asets:
        if aset.step not in res_steps:
            curved.setdefault(aset.step, []).extend(curved_arrows(out, spec, aset, names, pluses,
                                                                  obstacles | bracket_obstacles(out, aset.step)))
    tags = {n: t for n in names if (t := make_tag(spec, n, preset)) is not None}
    if tags:
        bottom = max([out.species[n].group.ink_bbox()[3] for n in names]
                     + [res.group.ink_bbox()[3] for res in out.resonance if res.row == r])
        place_tags(tags, {n: out.species[n].group.ink_bbox() for n in tags}, bottom, preset)
        out.numbers.update(tags)
        items += tag_groups(tags, "" if nrows == 1 else f"-row-{r + 1}")
    children = [_group(it) for it in items]
    for n, arrows in sorted(curved.items()):
        out.curved += arrows
        children.append(Group(f"curved-arrows-step-{n}", [a.group for a in arrows]))
        items += arrows
    return Row(Group(f"row-{r + 1}", children), items)


def _meeting_pairs(spec: Spec, out: SchemeLayout, step: int) -> list[frozenset]:
    """Pairs of step `step`'s species that a fishhook's between(a, b) joins: a and b in different
    species, so the arrow aims at their midpoint, on or near the '+' between them (mechanism)."""
    pairs = []
    for aset in spec.arrow_sets():
        if aset.step != step:
            continue
        owner = {a.map: n for n in aset.sources for a in out.species[n].mol.atoms if a.map}
        for arr in aset.arrows:
            t = arr.target
            if arr.type == "fishhook" and t.kind == "between" and all(m in owner for m in t.atoms):
                pair = frozenset(owner[m] for m in t.atoms)
                if len(pair) == 2:
                    pairs.append(pair)
    return pairs


def tail_directions(spec: Spec, mols: dict[str, Molecule]) -> dict[str, dict[int, dict[str, Point]]]:
    """species -> atom index -> {"pair" | "radical": direction to its arrow's target}, for
    lp(n) and electron(n) tails, so that dot set is drawn facing the target. A target in
    another species lies along the row: right if drawn later, left if earlier."""
    pos = {n: k for k, n in enumerate(spec.order())}
    out: dict[str, dict] = {n: {} for n in mols}
    for aset in spec.arrow_sets():
        where = {a.map: (n, a) for n in aset.sources for a in mols[n].atoms if a.map}
        for k, arr in enumerate(aset.arrows):
            src, dst = arr.source, arr.target
            if src.kind not in ("lp", "electron") or src.atoms[0] not in where:
                continue
            n, a = where[src.atoms[0]]
            side = spec.arrow_override(aset.step, aset.offset + k).tail_side
            if src.kind == "electron" and side:  # a radical goes where its arrow is told to leave
                out[n].setdefault(a.idx, {}).setdefault("radical", SIDES[side])
                continue
            m = next((x for x in dst.atoms if x != src.atoms[0]), dst.atoms[0])
            if m not in where:
                continue
            tn, ta = where[m]
            d = unit(sub(ta.p, a.p)) if tn == n and ta.idx != a.idx else ((1.0, 0.0) if pos[tn] >= pos[n] else (-1.0, 0.0))
            if src.kind == "electron" and dst.kind == "between" and tn == n:
                d = _clear_of_ring_partner(mols[n], a, ta, aset.arrows, {x: q for x, (sp, q) in where.items() if sp == n}) or d
            out[n].setdefault(a.idx, {}).setdefault("pair" if src.kind == "lp" else "radical", d)
    return out


def _clear_of_ring_partner(mol: Molecule, a, b, arrows, where) -> Point | None:
    """A radical on `a` whose fishhook forms a π bond to its neighbor `b`, the other fishhook
    coming from b's ring double bond (phenoxy: C3=C4 -> C4-O): that one leaves inside the ring
    and crosses b's other ring bond (Planner.ring_swept) to land on the side of a-b facing it, so
    the radical faces the other side and the two meet from opposite sides (user decision
    2026-12-10). `where`: the species' atoms by map number. The direction, or None when no such
    partner."""
    bonds = {frozenset((x.a, x.b)): x for x in mol.bonds}
    ab = bonds.get(frozenset((a.idx, b.idx)))
    if ab is None or ab.ring:
        return None
    for arr in arrows:
        src, dst = arr.source, arr.target
        if src.kind != "bond" or arr.type != "fishhook" or dst.kind != "between" \
                or not all(x in where for x in (*src.atoms, *dst.atoms)) \
                or {where[x].idx for x in dst.atoms} != {a.idx, b.idx}:
            continue
        ends = [where[x] for x in src.atoms]
        if b.idx not in {x.idx for x in ends}:
            continue
        k = next(x for x in ends if x.idx != b.idx)
        pi = bonds.get(frozenset((b.idx, k.idx)))
        if pi is None or pi.order != 2 or not pi.ring:
            continue
        others = [mol.atoms[j] for j, e in mol.neighbors(b.idx) if e.ring and j != k.idx]
        if len(others) != 1:
            continue
        u = unit(sub(b.p, a.p))
        n = (-u[1], u[0])
        return n if dot(n, sub(others[0].p, a.p)) < 0 else (u[1], -u[0])
    return None


def _moved(ds: DotSet, d: Point) -> DotSet:
    return DotSet(ds.atom, ds.kind, add(ds.center, d), ds.direction, ds.side, [add(p, d) for p in ds.dots])


def bracket_obstacles(lay: SchemeLayout, step: int) -> dict[str, Parts]:
    """The ends of the resonance brackets just before `step` (parts.bracket_end_parts), which its
    curved arrows cross only through the bars' middles; none when there are none or `step` is
    itself a resonance step."""
    res = {x.n: x for x in lay.resonance}
    prev = res.get(step - 1)
    if step in res or prev is None or prev.group is None or not prev.group.children:
        return {}
    return bracket_end_parts(prev.group, lay.preset.lengths.margin_width)


def curved_arrows(lay: SchemeLayout, spec: Spec, aset: ArrowSet, row: list[str] | None = None,
                  pluses: list[TextRun] | None = None, obstacles: dict[str, Parts] | None = None) -> list[MechArrow]:
    """One arrow set's curved arrows on its placed species (mechanism.plan_step), avoiding the
    species and plus signs of its row (default: all) and `obstacles` (its reaction and
    resonance arrows)."""
    atoms, bonds, centroids = {}, set(), {}
    for n in aset.sources:
        p = lay.species[n]
        mol, d, off = p.mol, p.drawer, p.offset
        sets = d.dot_sets()
        for a in mol.atoms:
            if a.map is None:
                continue
            box = None
            if a.idx in d.labels:
                b = d.labels[a.idx].elem_ink_box()
                box = shift_box(b, off)
            atoms[a.map] = AtomRef(n, a.idx, add(a.p, off), box, [_moved(ds, off) for ds in sets.get(a.idx, [])])
        for b in mol.bonds:
            ma, mb = mol.atoms[b.a].map, mol.atoms[b.b].map
            if ma and mb:
                bonds.add(frozenset((ma, mb)))
        centroids[n] = (sum(a.x for a in mol.atoms) / len(mol.atoms) + off[0],
                        sum(a.y for a in mol.atoms) / len(mol.atoms) + off[1])
    overrides = [spec.arrow_override(aset.step, aset.offset + k) for k in range(len(aset.arrows))]
    parts = {n: species_parts(lay.species[n].group, lay.species[n].mol, lay.species[n].offset)
             for n in (row if row is not None else lay.species)}  # with the mol: bond names, the labels an arrow leaves
    parts |= obstacles or {}
    return plan_step(aset.step, list(aset.arrows), overrides, lay.preset, atoms, bonds, centroids, parts,
                     [r.bbox() for r in (pluses if pluses is not None else lay.pluses)], aset.offset)

