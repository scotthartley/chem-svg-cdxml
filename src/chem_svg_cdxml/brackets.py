"""Square brackets around resonance contributors (style-spec.md §4.1, §4.3; resonance_x*).

ChemDraw strokes each bracket as three segments: a vertical bar and two lips of lip_length
pointing toward the content, stroke_width wide (exempt). Ours is one stroked polyline with
miter joins, so the outer corners are square (ChemDraw's butt-capped segments leave a
stroke_width / 2 notch there). The layout places the bar gap_x from the content ink and the
lips gap_above / gap_below beyond it (stroke centers).
"""

from __future__ import annotations

import math

from .geometry import Point, add, length, mul, sub, unit
from .preset import Preset
from .scene import Group, Path, Polyline


def square_bracket(x: float, top: float, bottom: float, side: str, preset: Preset, name: str = "bracket",
                   lip: float | None = None) -> Group:
    """'[' (side "left": lips point right) or ']' (side "right") with its bar's stroke center at
    x and its lips' stroke centers at top and bottom. `lip`: its lips' length (default
    bracket.lip_length; polymers: polymer.lip_per_height x the bar)."""
    b = preset.bracket
    n = b.lip_length if lip is None else lip
    lip = x + (n if side == "left" else -n)
    pts = [(lip, top), (x, top), (x, bottom), (lip, bottom)]
    return Group(name, [Polyline(pts, b.stroke_width, source=name)])


def bracket_ys(box: tuple, preset: Preset) -> tuple[float, float]:
    """The lips' stroke centers (top, bottom) of brackets around a content ink box."""
    return box[1] - preset.bracket.gap_above, box[3] + preset.bracket.gap_below


def bracket_pair(box: tuple, preset: Preset, name: str) -> tuple[Group, Group]:
    """Brackets around a content ink box (x0, y0, x1, y1): `<name>-left` and `<name>-right`."""
    b = preset.bracket
    top, bottom = bracket_ys(box, preset)
    return (square_bracket(box[0] - b.gap_x, top, bottom, "left", preset, f"{name}-left"),
            square_bracket(box[2] + b.gap_x, top, bottom, "right", preset, f"{name}-right"))


def bar_bracket(p0: Point, p1: Point, shape: str, preset: Preset, name: str) -> Group:
    """A bracket on the bar p0 -> p1, its content on the left of p0 -> p1 (y down), in any direction (a polymer's
    repeat brackets, style-spec.md §17.2). Square: the bar and two lips of polymer.lip_per_height x its length
    toward the content. Round (ChemDraw's Round bracket, polymer_2_x1.0): an arc through p0 and p1 of radius
    polymer.round_radius_per_chord x the chord, bulging away from the content, drawn as one cubic per <= 60 deg."""
    w = preset.bracket.stroke_width
    u = unit(sub(p1, p0))
    n = (-u[1], u[0])  # toward the content
    c = length(sub(p1, p0))
    if shape != "round":
        lip = preset.polymer.lip_per_height * c
        pts = [add(p0, mul(n, lip)), p0, p1, add(p1, mul(n, lip))]
        return Group(name, [Polyline(pts, w, source=name)])
    r = preset.polymer.round_radius_per_chord * c
    half = math.asin(min(c / (2 * r), 1.0))  # half the arc's angle
    center = add(mul(add(p0, p1), 0.5), mul(n, r * math.cos(half)))
    a0 = math.atan2(p0[1] - center[1], p0[0] - center[0])
    a1 = math.atan2(p1[1] - center[1], p1[0] - center[0])
    sweep = (a1 - a0 + math.pi) % (2 * math.pi) - math.pi
    parts = max(1, math.ceil(abs(sweep) / math.radians(60) - 1e-9))
    k = 4 / 3 * math.tan(sweep / parts / 4) * r
    segs: list[tuple] = [("M", p0)]
    for j in range(parts):
        t0, t1 = a0 + sweep * j / parts, a0 + sweep * (j + 1) / parts
        q0 = (center[0] + r * math.cos(t0), center[1] + r * math.sin(t0))
        q1 = (center[0] + r * math.cos(t1), center[1] + r * math.sin(t1))
        d0, d1 = (-math.sin(t0), math.cos(t0)), (-math.sin(t1), math.cos(t1))
        segs.append(("C", add(q0, mul(d0, k)), sub(q1, mul(d1, k)), q1 if j < parts - 1 else p1))
    return Group(name, [Path(segs, fill=False, stroke=w, closed=False, source=name)])
