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
from chem_svg_cdxml.figure import Figure, build_figure
from chem_svg_cdxml.placed import Placed
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.preview import crops, rasterize, rasterize_file
from chem_svg_cdxml.svg_writer import FONT_FAMILY, PADDING, faces_used, ink_box, num, to_svg

MAP_COLOR = "#d01c5b"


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
    root = fig.root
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
    for line in fig.report():
        print(line, file=sys.stderr)
    paths = [svg_path, png_path]
    if cdxml is not None:
        cdxml_path = out_dir / f"{stem}.cdxml"
        cdxml_path.write_text(cdxml)
        paths.append(cdxml_path)
    if with_crops:
        for old in out_dir.glob(f"{stem}_crop_*.png"):  # a crop from an earlier render of this spec (r4)
            old.unlink()
        boxes = fig.crop_boxes(offset)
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
