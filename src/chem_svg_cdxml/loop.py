"""The propagation loop (style-spec.md §15.6; release-1.1.md F10): a small circular arrow beside a
species, the arrow of a step that gives the species back (Pn• + M → Pn+1•, a RAFT chain's
propagation), with its text ("+ M", k_p) outside it.

No reference (user decision 2026-12-15): the arrow is an arc arrow of §15.1 (the circle from its
center, radius and sweep; the measured head on the chord), and its size and offsets are the
presets' `loop:` placement defaults (ours, unmeasured):

- The loop sits on one side of the species (`side`: top, bottom, left, right): its circle's
  center on the line along that side's normal through the radical (a species with one radical
  atom: the loop is that radical's) or else through the species' ink-box center, its circle
  `loop.gap` (plus half a shaft) beyond the species' ink hull.
- The arc sweeps `loop.sweep` degrees, its opening centered on the direction back to the species,
  so the arrow leaves the species and comes back to it; `direction` clockwise (default) or
  counterclockwise on screen.
- The text lines (richtext, caption size, stacked at line_pitch and centered on each other) sit
  beyond the circle on the same side, their ink box `loop.text_gap` from the circle's ink.

The loop's group (`loop-<name>`: the arrow, then the text runs) is the last child of the species'
group, so every layout measures the species with it (row heights, cycle boxes, clash checks). The
CDXML writes the arc as §15.3's arc arrow and the text as a centered caption (Placed.loop)."""

from __future__ import annotations

import math
from dataclasses import dataclass

from . import richtext
from .arrows import arc_arrow
from .geometry import Point, add, mul
from .ink import beyond, ink_of
from .preset import Preset
from .scene import Group

SIDES = {"top": (0.0, -1.0), "bottom": (0.0, 1.0), "left": (-1.0, 0.0), "right": (1.0, 0.0)}


@dataclass
class LoopRecord:
    """A drawn loop, for the CDXML: its circle, tail and tip angles (radians, counter-clockwise on
    screen from +x), its group and its text lines."""
    center: Point
    r: float
    a0: float
    a1: float
    group: Group
    lines: list[richtext.Line]
    variant: str | None = None
    monomer: tuple | None = None  # (Molecule, Drawer, offset) of the drawn monomer, if any

    def translate(self, dx: float, dy: float) -> None:  # the group moves with the species' group
        self.center = add(self.center, (dx, dy))
        if self.monomer is not None:
            m, d, o = self.monomer
            self.monomer = (m, d, add(o, (dx, dy)))


def side_facing(angle: float) -> str:
    """The side whose normal is nearest the direction `angle` (radians, counter-clockwise on screen)."""
    u = (math.cos(angle), -math.sin(angle))
    return max(SIDES, key=lambda s: SIDES[s][0] * u[0] + SIDES[s][1] * u[1])


def draw_loop(name: str, species: Group, text: list[str], side: str, clockwise: bool, preset: Preset,
              variant: str | None = None, anchor: Point | None = None, monomer: tuple | None = None) -> LoopRecord:
    """The loop beside `species` (its drawn group; module docstring), on the line through `anchor`
    (default: the ink-box center), as a LoopRecord. Appends the loop's group to `species`."""
    lp = preset.loop
    d = SIDES[side]
    hull = ink_of([species]).hull()
    b = species.ink_bbox()
    mid = ((b[0] + b[2]) / 2, (b[1] + b[3]) / 2)
    if anchor is not None:  # along the side's normal through the anchor, from the box's center line
        mid = (anchor[0], mid[1]) if d[0] == 0.0 else (mid[0], anchor[1])
    w = preset.arrow.shaft_width
    r = lp.radius
    t = beyond(hull, mid, d, lp.gap + r + w / 2)
    C = add(mid, mul(d, t))
    a_in = math.atan2(d[1], -d[0])  # back toward the species (screen y down: angle of -d)
    gh = math.radians(360.0 - lp.sweep) / 2
    a0, a1 = (a_in - gh, a_in - 2 * math.pi + gh) if clockwise else (a_in + gh, a_in + 2 * math.pi - gh)
    g = Group(f"loop-{name}", [arc_arrow(C, r, a0, a1, preset, f"loop-{name}", variant)])
    lines = _block(text, preset, f"loop:{name}")
    reach = r + w / 2  # how far beyond C the stack has reached along d
    if lines:
        box = richtext_box(lines)
        support = abs(d[0]) * (box[2] - box[0]) / 2 + abs(d[1]) * (box[3] - box[1]) / 2
        far = add(C, mul(d, reach + lp.text_gap + support))
        dx, dy = far[0] - (box[0] + box[2]) / 2, far[1] - (box[1] + box[3]) / 2
        for ln in lines:
            ln.shift(dx, dy)
        g.children += [run for ln in lines for run in ln.runs]
        reach += lp.text_gap + 2 * support
    placed = None
    if monomer is not None:  # the monomer's structure beyond the text (or the circle), centered on the line
        mol, drawer = monomer
        mg = drawer.draw(f"loop-{name}-monomer")
        b = mg.ink_bbox()
        support = abs(d[0]) * (b[2] - b[0]) / 2 + abs(d[1]) * (b[3] - b[1]) / 2
        far = add(C, mul(d, reach + lp.text_gap + support))
        dx, dy = far[0] - (b[0] + b[2]) / 2, far[1] - (b[1] + b[3]) / 2
        mg.translate(dx, dy)
        g.children.append(mg)
        placed = (mol, drawer, (dx, dy))
    species.children.append(g)
    return LoopRecord(C, r, a0, a1, g, lines, variant, placed)


def _block(texts: list[str], preset: Preset, src: str) -> list[richtext.Line]:
    size = preset.text.caption_size
    out: list[richtext.Line] = []
    base = 0.0
    for t in texts:
        ln = richtext.layout_line(t, 0.0, 0.0, size, preset, src)
        if out:
            base += richtext.line_pitch(out[-1], ln, size, preset)
        ln.shift(-ln.advance / 2, base)
        out.append(ln)
    return out


def richtext_box(lines: list[richtext.Line]) -> tuple:
    from .geometry import union_box
    return union_box([ln.ink() for ln in lines])
