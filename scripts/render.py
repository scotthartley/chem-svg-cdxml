"""Render a spec to SVG + PNG + CDXML: a scheme (steps), a catalytic cycle, or species side by side.

Layout is chem_svg_cdxml.figure.build_figure, shared with scripts/gallery.py. Writes <stem>.svg,
<stem>.png (4 px/pt) and <stem>.cdxml next to the spec, or in --out, and prints the drawing's size.

- <stem>.cdxml, for ChemDraw (chem_svg_cdxml.cdxml_writer, style-spec.md §13), is in the SVG's
  coordinates, from the same layout: species (Lewis structures included), schemes (arrows,
  conditions, plus signs, numbers, <scheme><step>: §13.1; curved arrows and dots: §13.2;
  abbreviations, resonance arrows, brackets: §13.3), catalytic cycles (arc arrows and tails as
  ChemDraw arc arrows: §15.1) and polymers (§17.1). What it can't write is a "warning: no CDXML:"
  line on stderr; the SVG and PNG are still written. Atom maps are not written.
- --no-cdxml skips the CDXML.
- --crops also writes zoomed crops (design.md §6.5, 16 px/pt), <stem>_crop_<name>.png, of:
  - every species: each labeled atom with a charge or dots (<species>-atom<id>), each polymer
    bracket corner (<species>-bracket-<k>-<side>-<top|bottom>), each transition-state δ label
    (<species>-delta<id>) and partial or hydrogen bond (<species>-<partial|hbond>-<bond>);
  - schemes: each curved arrow (arrow-<step>-<index>), resonance arrow (resonance-<step>-<k>),
    both ends of each equilibrium arrow (equilibrium-<step>-<tail|head>), each ⇒ chevron
    (retro-<step>) and no-reaction mark (no-reaction-<step>), each resonance bracket corner
    (bracket-<step>-<left|right>-<top|bottom>);
  - cycles: each arc arrow's head, and an equilibrium arc's tail end (cycle-arc-<n>-<head|tail>),
    and each tail (cycle-<in|out>-<n>-<i>).
- --maps also writes <stem>_maps.png: the drawing with every mapped atom's map number in small red
  type beside it, for choosing arrows and orientations. The overlay is preview only: it goes into
  a copy of the SVG text, never into <stem>.svg.
- --affinity writes for Affinity: each arrowhead as a separate filled shape instead of an SVG
  <marker> (Affinity drops markers on import), and bold/italic text as a bare face name
  ("Helvetica Bold"), which Affinity needs and Inkscape and Chrome can't resolve. The default
  output is for Inkscape and browsers; its markers follow edits.

Each curved arrow's bow, each chair's axial and equatorial groups, and a cycle's radius, free arc
and any tail still crowded are printed on stderr. A spec that can't be drawn (a schema, chemistry
or layout error) prints "error: ..." on stderr and exits 1, without a traceback;
scripts/validate.py lists every problem.

Usage: uv run python scripts/render.py spec.yaml [--out DIR] [--px-per-pt 4] [--crops] [--maps] [--affinity] [--no-cdxml]
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

from pydantic import ValidationError

from chem_svg_cdxml.cdxml_writer import CdxmlUnsupported
from chem_svg_cdxml.cycle import CycleLayout
from chem_svg_cdxml.figure import Figure, build_figure
from chem_svg_cdxml.geometry import arc_point, pad_box, shift_box, union_box
from chem_svg_cdxml.layout import SchemeLayout
from chem_svg_cdxml.placed import Placed
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.preview import crops, rasterize, rasterize_file
from chem_svg_cdxml.scene import Group
from chem_svg_cdxml.svg_writer import FONT_FAMILY, PADDING, faces_used, ink_box, num, to_svg

MAP_COLOR = "#d01c5b"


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


def map_labels(species: dict[str, Placed], bond_length: float,
               offset: tuple[float, float]) -> list[tuple[str, float, float]]:
    """(map number, x, y) in the SVG frame for every mapped atom drawn. An unlabeled carbon's
    number sits 0.45 bond lengths out, away from its bonds; a labeled atom's 0.6 out on the
    diagonal farthest from its bonds (its lone pairs sit on the sides, a charge top right)."""
    dx, dy = offset
    bl = bond_length
    diagonals = [(0.7071, 0.7071), (-0.7071, 0.7071), (-0.7071, -0.7071), (0.7071, -0.7071)]  # y down
    out = []
    for p in species.values():
        ox, oy = p.offset
        labeled = set(p.drawer.labels) if p.drawer else set()
        for a in p.mol.atoms:
            if not a.map:
                continue
            bonds = []
            for j, _ in p.mol.neighbors(a.idx):
                b = p.mol.atoms[j]
                n = math.hypot(b.x - a.x, b.y - a.y) or 1.0
                bonds.append(((b.x - a.x) / n, (b.y - a.y) / n))
            vx, vy = sum(u for u, _ in bonds), sum(v for _, v in bonds)
            n = math.hypot(vx, vy)
            if a.idx in labeled or n < 1e-6:
                ux, uy = max(diagonals, key=lambda d: min((-(d[0] * u + d[1] * v) for u, v in bonds), default=1))
                d = 0.6 * bl
            else:
                ux, uy, d = -vx / n, -vy / n, 0.45 * bl
            out.append((str(a.map), a.x + ox + dx + d * ux, a.y + oy + dy + d * uy))
    return out


def maps_svg(fig: Figure) -> str:
    """A copy of the figure's SVG with the map-number overlay (and room for it at the edges)."""
    bl = load_preset(fig.spec.preset).lengths.bond_length
    svg, offset = to_svg(fig.root, padding=PADDING + 0.6 * bl)
    size = 0.3 * bl
    texts = [f'    <text x="{num(x)}" y="{num(y + 0.35 * size)}" font-family="{FONT_FAMILY}" font-size="{num(size)}" '
             f'font-weight="bold" text-anchor="middle" fill="{MAP_COLOR}" stroke="#fff" stroke-width="{num(size / 4)}" '
             f'paint-order="stroke">{m}</text>' for m, x, y in map_labels(fig.species, bl, offset)]
    return svg.replace("</svg>", "\n".join(['  <g id="atom-maps">', *texts, "  </g>", "</svg>"]))


def render(spec_path: Path, out_dir: Path | None = None, *, px_per_pt: float = 4.0,
           with_crops: bool = False, with_maps: bool = False, affinity: bool = False,
           with_cdxml: bool = True) -> list[Path]:
    fig = build_figure(spec_path)
    root, lay, cyc = fig.root, fig.scheme, fig.cycle
    svg, offset = to_svg(root, affinity=affinity)
    cdxml = None
    if with_cdxml:
        try:
            cdxml = fig.cdxml(offset)
        except CdxmlUnsupported as e:
            print(f"warning: no CDXML: {e}", file=sys.stderr)
    out_dir = out_dir or spec_path.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = spec_path.stem
    svg_path = out_dir / f"{stem}.svg"
    svg_path.write_text(svg)
    png_path = rasterize_file(svg_path, out_dir / f"{stem}.png", px_per_pt)
    for f in faces_used(root):
        if "FALLBACK" in f:
            print(f"warning: labels measured with fallback font {f}", file=sys.stderr)
    b = ink_box(root)
    print(f"{stem}: {b[2] - b[0]:.1f} x {b[3] - b[1]:.1f} pt (ink)", file=sys.stderr)
    for a in lay.curved if lay else []:
        dx, dy = a.p3[0] - a.c2[0], a.p3[1] - a.c2[1]  # its travel at the head: it comes in from the other side
        came = ("left" if dx > 0 else "right") if abs(dx) > abs(dy) else ("top" if dy > 0 else "bottom")
        print(f"  curved arrow step {a.step} index {a.index} ({a.spec.from_} -> {a.spec.to}): bow {a.bow}, "
              f"approach {came}" + (" (S)" if a.s_shape else "") + " (overrides: bow, approach, bulge 0.1-2)",
              file=sys.stderr)
    for p in fig.species.values():
        if getattr(p.mol, "chair_summary", None):
            print(f"  chair {p.name}: {p.mol.chair_summary}", file=sys.stderr)
    if cyc:
        print(f"  cycle: radius {cyc.radius:.2f} pt, free arc {cyc.free:.2f} pt", file=sys.stderr)
        for t in cyc.tails:
            if t.clash:
                print(f"  warning: cycle step {t.n} {t.side} tail {t.index}: {t.clash}", file=sys.stderr)
    if fig.cycles:
        for name, c in fig.cycles.cycles.items():
            print(f"  cycle {name}: radius {c.radius:.2f} pt, free arc {c.free:.2f} pt", file=sys.stderr)
            for t in c.tails:
                if t.clash:
                    print(f"  warning: cycle {name} step {t.n} {t.side} tail {t.index}: {t.clash}", file=sys.stderr)
        for m in fig.cycles.meshes:
            print(f"  mesh {m.index} ({m.parent} -> {m.child}): gap {m.gap:.1f} pt", file=sys.stderr)
        for c in fig.cycles.connectors:
            print(f"  connector {c.index} ({c.link.from_} -> {c.link.to}): {math.dist(c.curve[0], c.curve[3]):.1f} pt "
                  "end to end" + (f"; warning: {c.clash}" if c.clash else ""), file=sys.stderr)
    paths = [svg_path, png_path]
    if cdxml is not None:
        cdxml_path = out_dir / f"{stem}.cdxml"
        cdxml_path.write_text(cdxml)
        paths.append(cdxml_path)
    if with_crops:
        for old in out_dir.glob(f"{stem}_crop_*.png"):  # a crop from an earlier render of this spec (r4)
            old.unlink()
        boxes = species_crop_boxes(fig.species, offset)
        if lay:
            boxes.update(scheme_crop_boxes(lay, offset))
        if cyc:
            boxes.update(cycle_crop_boxes(cyc, offset))
        for c in fig.cycles.cycles.values() if fig.cycles else []:
            boxes.update(cycle_crop_boxes(c, offset))
        paths += crops(svg, boxes, out_dir, prefix=f"{stem}_crop_")
    if with_maps:
        maps_png = out_dir / f"{stem}_maps.png"
        maps_png.write_bytes(rasterize(maps_svg(fig), px_per_pt))
        paths.append(maps_png)
    return paths


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("spec", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--px-per-pt", type=float, default=4.0)
    ap.add_argument("--crops", action="store_true",
                    help="also write zoomed crops: charged / dotted atoms, δ labels and TS bonds, polymer and resonance "
                         "bracket corners, curved, resonance, equilibrium, ⇒ and no-reaction arrows, cycle arcs and "
                         "tails (module docstring)")
    ap.add_argument("--maps", action="store_true",
                    help="also write <stem>_maps.png with each mapped atom's map number (preview only)")
    ap.add_argument("--affinity", action="store_true",
                    help="write for Affinity: arrowheads as separate shapes (it drops SVG markers), bold/italic as face names")
    ap.add_argument("--no-cdxml", dest="cdxml", action="store_false", help="don't write <stem>.cdxml for ChemDraw")
    args = ap.parse_args(argv)
    try:
        paths = render(args.spec, args.out, px_per_pt=args.px_per_pt, with_crops=args.crops, with_maps=args.maps,
                       affinity=args.affinity, with_cdxml=args.cdxml)
    except ValidationError as e:  # a spec error: one line per problem, as validate.py prints it
        for err in e.errors():
            print(f"error: schema: {err['loc']}: {err['msg']}", file=sys.stderr)
        return 1
    except (ValueError, FileNotFoundError, RuntimeError) as e:
        print(f"error: {e}\n(scripts/validate.py {args.spec} lists every problem)", file=sys.stderr)
        return 1
    for p in paths:
        print(p)
    return 0


if __name__ == "__main__":
    sys.exit(main())
