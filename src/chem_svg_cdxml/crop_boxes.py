"""Zoomed-crop boxes for render.py --crops (design.md §6.5): name -> box in the SVG frame, per kind
of layout (Figure.crop_boxes picks the ones that apply)."""

from __future__ import annotations

from .cycle import CycleLayout
from .geometry import arc_point, pad_box, shift_box, union_box
from .layout import SchemeLayout
from .placed import Placed
from .scene import Group


def _bond_ids(source: str) -> list[str]:
    """The bond ids a leaf's source names ("bond:3" or "bond:3,4"; geometry_checks reads it the same way)."""
    return source.removeprefix("bond:").split(",") if source.startswith("bond:") else []


def _leaf_box(group: Group, pred) -> tuple | None:
    """The union of the boxes of the leaves whose source passes `pred`."""
    return union_box(leaf.bbox() for leaf in group.leaves() if pred(getattr(leaf, "source", "")))


def species_crop_boxes(species: dict[str, Placed], offset: tuple[float, float]) -> dict[str, tuple]:
    """name -> box in the SVG frame: each labeled atom with a charge or dots (the union of its
    label runs, charge bars and dots), each δ label and partial or hydrogen bond, and each polymer
    bracket corner (6 pt around it)."""
    out = {}
    for name, p in species.items():
        if p.drawer is not None:
            dots = p.drawer.dot_sets()
            for i in p.drawer.labels:
                a = p.mol.atoms[i]
                if a.charge or dots.get(i):
                    box = _leaf_box(p.group, f"atom:{a.id}".__eq__)
                    out[f"{name}-atom{a.id}"] = shift_box(box, offset)
            for a in p.mol.atoms:  # transition states: δ labels with their atom and bonds nearby
                if a.partial_charge is not None:
                    box = _leaf_box(p.group, f"atom:{a.id}".__eq__)
                    out[f"{name}-delta{a.id}"] = shift_box(pad_box(box, 4), offset)
            for b in p.mol.bonds:  # ... and each partial or hydrogen bond
                if b.ts:
                    box = _leaf_box(p.group, lambda src, bid=b.id: bid in _bond_ids(src))
                    if box is not None:
                        out[f"{name}-{b.ts}-{b.id}"] = shift_box(pad_box(box, 2), offset)
        for g in _groups(p.group):
            tail = g.id.rsplit("-bracket-", 1)
            if len(tail) != 2 or not g.id.startswith(f"species-{name}-"):
                continue
            b = g.bbox()
            x = b[0] if tail[1].endswith("left") else b[2]
            for corner, y in (("top", b[1]), ("bottom", b[3])):
                out[f"{name}-bracket-{tail[1]}-{corner}"] = shift_box(pad_box((x, y, x, y), 6), offset)
    return out


def _groups(g: Group):
    for c in g.children:
        if isinstance(c, Group):
            yield c
            yield from _groups(c)


def scheme_crop_boxes(lay: SchemeLayout, offset: tuple[float, float]) -> dict[str, tuple]:
    """name -> box in the SVG frame: each curved arrow, ⇒ chevron and no-reaction mark, each resonance arrow, each end of an equilibrium arrow (12 pt long) and each resonance
    bracket corner (6 pt around it)."""
    def moved(b):
        return shift_box(b, offset)
    out = {f"arrow-{a.step}-{a.index}": moved(a.group.bbox()) for a in lay.curved}
    for st in lay.steps:
        if st.kind == "retro" or st.kind.startswith("no_reaction"):  # ⇒'s chevron; the no-reaction mark
            b = st.group.bbox()
            x = st.head[0] if st.kind == "retro" else (st.tail[0] + st.head[0]) / 2
            name = "retro" if st.kind == "retro" else "no-reaction"
            out[f"{name}-{st.n}"] = moved((x - 12, b[1] - 1, x + (1 if st.kind == "retro" else 12), b[3] + 1))
        elif st.kind != "forward":
            b = st.group.bbox()
            out[f"equilibrium-{st.n}-tail"] = moved((b[0] - 1, b[1] - 1, b[0] + 12, b[3] + 1))
            out[f"equilibrium-{st.n}-head"] = moved((b[2] - 12, b[1] - 1, b[2] + 1, b[3] + 1))
    for res in lay.resonance:
        for k, a in enumerate(res.arrows, 1):
            out[f"resonance-{res.n}-{k}"] = moved(a.group.bbox())
        for g in res.group.children:
            pts = g.children[0].points
            for corner, (x, y) in (("top", pts[1]), ("bottom", pts[2])):
                out[f"bracket-{res.n}-{g.id.rsplit('-', 1)[-1]}-{corner}"] = moved(pad_box((x, y, x, y), 6))
    return out


def cycle_crop_boxes(cyc: CycleLayout, offset: tuple[float, float]) -> dict[str, tuple]:
    """name -> box in the SVG frame: 12 pt round each arc arrow's tip (and an equilibrium arc's
    tail too, where its back shaft's head is), and each tail (its path, without its item)."""
    out = {}
    for a in cyc.arcs:
        ends = [("head", a.a1)] + ([("tail", a.a0)] if a.kind != "forward" else [])
        for end, ang in ends:
            x, y = arc_point(cyc.center, cyc.radius, ang)
            out[f"{cyc.ids}-arc-{a.n}-{end}"] = shift_box(pad_box((x, y, x, y), 6), offset)
    for t in cyc.tails:
        out[f"{cyc.ids}-{t.side}-{t.n}-{t.index}"] = shift_box(pad_box(t.path.bbox(), 2), offset)
    return out
