"""Drawn things as obstacles, in scheme coordinates (scene leaves -> segments, boxes and dots):
a species' bonds, labels, charges and dots (species_parts) and a reaction or resonance arrow's
shaft and heads (arrow_parts). The curved-arrow planner (mechanism.py) and the geometry checks
(label_checks.py, geometry_checks.py) read them."""

from __future__ import annotations

from dataclasses import dataclass, field

from .chem import Molecule
from .geometry import Point, add, mul, seg_point_dist, sub, unit
from .scene import Circle, Group, Polygon, Polyline, TextRun


@dataclass
class Parts:
    """What a curved arrow must avoid in one species, in scheme coordinates."""
    bonds: list = field(default_factory=list)  # (a, b, half width, source)
    labels: list = field(default_factory=list)  # (ink box, text, source), one per text run
    charges: list = field(default_factory=list)  # (a, b, half width, source)
    dots: list = field(default_factory=list)  # (Circle, "lone pair" | "radical")
    mol: Molecule | None = None  # for naming a crossed bond by its atoms (bond_name)
    offset: Point = (0.0, 0.0)  # mol coordinates + offset = scheme coordinates
    reaction_arrow: bool = False  # a reaction or resonance arrow (arrow_parts): kept margin_width off

    def bond_name(self, src: str, c: Point, d: Point) -> str:
        """The bond of scene source src nearest the segment c-d, by its atoms (C3-H4, the ids spec
        references use); a chain polyline's source lists several bonds. src itself without a mol."""
        if self.mol is None or not src.startswith("bond:"):
            return src
        by_id = {b.id: b for b in self.mol.bonds}
        bonds = [by_id[i] for i in src[5:].split(",") if i in by_id]
        if not bonds:
            return src
        mid, (ox, oy) = mul(add(c, d), 0.5), self.offset
        at = lambda i: (self.mol.atoms[i].p[0] + ox, self.mol.atoms[i].p[1] + oy)
        bd = min(bonds, key=lambda b: seg_point_dist(mid, at(b.a), at(b.b)))
        lab = lambda i: f"{self.mol.atoms[i].abbrev or self.mol.atoms[i].element}{self.mol.atoms[i].id}"
        return f"{lab(bd.a)}-{lab(bd.b)}"


def segments(points: list, closed: bool = False) -> list[tuple]:
    pts = points + ([points[0]] if closed and len(points) > 2 else [])
    return list(zip(pts, pts[1:]))


def species_parts(group: Group, mol: Molecule | None = None, offset: Point = (0.0, 0.0)) -> Parts:
    """Bonds, labels, charges and dots of a drawn species (draw_mol.Drawer.draw groups); mol and
    offset only name crossed bonds (Parts.bond_name)."""
    out = Parts(mol=mol, offset=offset)
    for g in group.children:
        if not isinstance(g, Group):
            continue
        kind = g.id.rsplit("-", 1)[-1]  # bonds | labels | charges | pairs (-lone-pairs) | radicals
        if g.id.startswith("loop-"):  # a propagation loop (loop.py): no part of the structure
            continue
        for leaf in g.leaves():
            if isinstance(leaf, Polyline):
                segs = [(a, b, leaf.width / 2, leaf.source) for a, b in segments(leaf.points, leaf.closed)]
                (out.charges if kind == "charges" else out.bonds).extend(segs)
            elif isinstance(leaf, Polygon):
                out.bonds += [(a, b, 0.0, leaf.source) for a, b in segments(leaf.points, True)]
            elif isinstance(leaf, TextRun) and leaf.bbox():
                out.labels.append((leaf.bbox(), leaf.text, leaf.source))
            elif isinstance(leaf, Circle) and kind == "charges":  # a circled charge's ring, as a disc
                out.charges.append((leaf.center, leaf.center, leaf.r + (leaf.stroke or 0.0) / 2, leaf.source))
            elif isinstance(leaf, Circle):
                out.dots.append((leaf, "radical" if kind == "radicals" else "lone pair"))
    return out


def bracket_end_parts(g: Group, stub: float) -> dict[str, Parts]:
    """A resonance step's brackets (brackets.bracket_pair: `<id>-left`, `<id>-right`) as obstacles
    for the next step's curved arrows, which reach the last contributor across a bar: each
    bracket's lips and `stub` of its bar from each corner, kept margin_width off like a reaction
    arrow; the rest of the bar may be crossed (M5 r7 aldol: user, 2026-12-18)."""
    out = {}
    for side in g.children:
        line = side.children[0]
        p0, c0, c1, p1 = line.points
        u = unit(sub(c1, c0))
        segs = [(p0, c0), (c0, add(c0, mul(u, stub))), (c1, sub(c1, mul(u, stub))), (c1, p1)]
        out[side.id] = Parts(bonds=[(a, b, line.width / 2, side.id) for a, b in segs], reaction_arrow=True)
    return out


def arrow_parts(g: Group) -> Parts:
    """A reaction or resonance arrow as an obstacle for curved arrows: its shaft and the
    outlines of its heads."""
    out = Parts(reaction_arrow=True)
    for shaft in g.leaves():
        for leaf in [shaft, *getattr(shaft, "head_leaves", list)()]:
            pts = leaf.points
            closed = not isinstance(leaf, Polyline)
            hw = leaf.width / 2 if isinstance(leaf, Polyline) else 0.0
            out.bonds += [(a, b, hw, g.id) for a, b in zip(pts, pts[1:] + (pts[:1] if closed else []))]
    return out
