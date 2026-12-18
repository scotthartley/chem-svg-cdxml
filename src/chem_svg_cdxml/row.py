"""Rules shared by everything laid out on a scheme row's axis: schemes and resonance rows
(layout.py), and a catalytic cycle's positions and tails (cycle.py).

- anchor_y / axis_dy: the y a species is centered on, and the move that puts it center_above_axis
  above the axis (layout.py's module docstring: rings, a lone label's cap height, RING_STRADDLE).
- plus: a '+' with its ink center on the same line; face_plus_width its ink width.
- number_baseline / center_under / place_tags: compound numbers and captions (placed.Tag) on one
  baseline, number_gap below the lowest ink, each ink-centered under its structure.

The axis is y = 0 of the frame the caller works in, unless it passes axis_y.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from . import richtext
from .preset import Preset
from .geometry import union_box
from .scene import Group, TextRun

if TYPE_CHECKING:
    from .placed import Placed, Tag

# A species whose rings straddle its ink center sits on that center instead of its nearest ring when the nearest
# ring on the other side is less than 1 / RING_STRADDLE times as far (anchor_y; unmeasured rule, user decision 2026-12-07).
RING_STRADDLE = 0.4


def anchor_y(p: Placed, use_rings: bool) -> float:
    """The y a species is centered on. A lone label (one atom, no bonds: H2O, Br-, HO-) uses the middle of its
    cap height above the label baseline, so subscripts and charges don't move it and neighbouring labels share
    a baseline; anything else its ink center, or with use_rings the ring center nearest it, unless the rings
    straddle it (RING_STRADDLE). A loop's ink (loop.py) is left out."""
    if len(p.mol.atoms) == 1 and not p.mol.bonds:
        runs = [r for r in p.group.leaves() if isinstance(r, TextRun) and r.source == "atom:1"]
        if runs:
            main = max(runs, key=lambda r: r.size)  # the label's own letters, not its subscripts or digits
            cap = main.face.ink_bounds("H", main.size)
            return main.y - (cap[1] + cap[3]) / 2
    # the structure's own ink: a propagation loop (and its monomer) sits over the species but doesn't move it
    # off the row's line (user decision 2026-12-15: Pn• lines up with the dormant chain)
    b = union_box([g.ink_bbox() for g in p.group.children if not (isinstance(g, Group) and g.id.startswith("loop-"))])
    cy = (b[1] + b[3]) / 2
    if use_rings and p.ring_centers:
        ys = [c[1] - cy for c in p.ring_centers]
        near = min(ys, key=abs)
        other = [abs(y) for y in ys if y * near < 0]  # the rings on the other side of the ink center
        if other and abs(near) >= RING_STRADDLE * min(other):
            return cy  # rings stacked across the center (a tie among them, or close to one): no ring is the anchor
        return cy + near
    return cy


def face_plus_width(preset: Preset) -> float:
    """Ink width of a '+' at caption size."""
    b = richtext.face_for("regular").ink_bounds("+", preset.text.caption_size)
    return b[2] - b[0]


def plus(x: float, axis_y: float, preset: Preset, i: int) -> tuple[TextRun, float]:
    """A '+' (regular, caption size) with its ink left at x and ink center center_above_axis
    above the axis. Returns the run and its ink right edge."""
    size = preset.text.caption_size
    face = richtext.face_for("regular")
    b = face.ink_bounds("+", size)
    cy = axis_y - preset.scheme.center_above_axis
    run = TextRun(x - b[0], cy + (b[1] + b[3]) / 2, size, "+", face, source=f"plus:{i}")
    return run, x - b[0] + b[2]


def axis_dy(p: Placed, preset: Preset, use_rings: bool) -> float:
    """The y move that puts species p's anchor (anchor_y) center_above_axis above the axis y = 0."""
    return -preset.scheme.center_above_axis - anchor_y(p, use_rings)


def number_baseline(bottom: float, lines: list[richtext.Line | Tag], preset: Preset) -> float:
    """The baseline of compound numbers set at y = 0 (placed.make_tag) that puts the tallest
    one's ink top number_gap below `bottom`, the lowest structure ink."""
    return bottom + preset.scheme.number_gap + max(-ln.ink()[1] for ln in lines)


def center_under(ln: richtext.Line | Tag, box: tuple, dy: float) -> None:
    """Move line or tag ln (set at the origin) so its ink is centered on box's x, and by dy down."""
    ink = ln.ink()
    ln.shift((box[0] + box[2]) / 2 - (ink[0] + ink[2]) / 2, dy)


def place_tags(tags: dict[str, Tag], boxes: dict[str, tuple], bottom: float, preset: Preset) -> None:
    """Put each tag (set at the origin, placed.make_tag) under its structure's ink box `boxes[name]`, all on
    the baseline that puts the tallest first line number_gap below `bottom` (number_baseline)."""
    base = number_baseline(bottom, list(tags.values()), preset)
    for n, tag in tags.items():
        center_under(tag, boxes[n], base)
