"""A spec file as a figure: the one place that decides what kind of spec it is (figure_kind).

- cycle: a catalytic cycle (cycles.single: cycle.build_cycle's one cycle), when the spec has `cycle:`;
- cycles: interacting cycles (cycles.build_cycles), when it has `cycles:`;
  both are a CyclesLayout (Figure.cycles), so everything after the layout has one path for them;
- scheme: an M2 scheme or M3/M4 mechanism (layout.build_scheme), when it has `steps:`;
- species: M1 species side by side (placed.m1_layout: with their numbers and captions) otherwise.

Each kind is one entry of KINDS: how to lay it out, and what the rest of the package and the
scripts ask of a layout (its species, its CDXML records, its geometry problems, render.py's crop
boxes and report lines). Figure's methods read the entry, so no caller decides the kind again.

The SVG is the figure's root (svg_writer.to_svg); its CDXML (Figure.cdxml) comes from the same
layout, in the SVG's frame.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .cdxml_writer import CdxScheme, cycles_records, m1_records, scheme_records, to_cdxml, warn_stderr
from .crop_boxes import cycle_crop_boxes, scheme_crop_boxes, species_crop_boxes
from .cycle import CycleLayout
from .cycles import CyclesLayout, build_cycles, single
from .geometry import Point
from .geometry_checks import check_cycles, check_mechanism, check_scheme
from .label_checks import check_labels, check_lewis, check_line_end_dots
from .layout import SchemeLayout, build_scheme
from .placed import M1Layout, Placed, m1_layout, tag_groups
from .scene import Group
from .spec import Spec, load_spec
from .svg_writer import svg_offset


@dataclass(frozen=True)
class Kind:
    """What a kind of figure does with its layout (`lay`: the Figure field `field` holds)."""
    field: str  # "scheme" | "cycles" | "m1"
    build: Callable[[Spec, Path, str], Any]  # (spec, base_dir, name) -> layout
    root: Callable[[Any, str], Group]  # (layout, name) -> the SVG's root group
    species: Callable[[Any], dict[str, Placed]]
    records: Callable[[Any, Spec, Point], CdxScheme]  # in the frame of the SVG written with the offset
    problems: Callable[[Any], list[str]]  # geometry problems (validate.py's "geometry:" lines)
    crop_boxes: Callable[[Any, Point], dict[str, tuple]]  # besides species_crop_boxes
    report: Callable[[Any], list[str]]  # render.py's stderr lines, chair lines included


def _chair_lines(species: dict[str, Placed]) -> list[str]:
    return [f"  chair {p.name}: {p.mol.chair_summary}" for p in species.values()
            if getattr(p.mol, "chair_summary", None)]


def _scheme_report(lay: SchemeLayout) -> list[str]:
    """Each curved arrow's bow and approach, then the chairs."""
    out = []
    for a in lay.curved:
        dx, dy = a.p3[0] - a.c2[0], a.p3[1] - a.c2[1]  # its travel at the head: it comes in from the other side
        came = ("left" if dx > 0 else "right") if abs(dx) > abs(dy) else ("top" if dy > 0 else "bottom")
        out.append(f"  curved arrow step {a.step} index {a.index} ({a.spec.from_} -> {a.spec.to}): bow {a.bow}, "
                   f"approach {came}" + (" (S)" if a.s_shape else "") + " (overrides: bow, approach, bulge 0.1-2)")
    return out + _chair_lines(lay.species)


def _cycles_report(lay: CyclesLayout) -> list[str]:
    """The chairs, then each cycle's radius, free arc and still-crowded tails, then the meshes."""
    out = _chair_lines(lay.species)
    for name, c in lay.cycles.items():
        what = f"cycle {name}" if name else "cycle"
        out.append(f"  {what}: radius {c.radius:.2f} pt, free arc {c.free:.2f} pt")
        out += [f"  warning: {what} step {t.n} {t.side} tail {t.index}: {t.clash}" for t in c.tails if t.clash]
    out += [f"  mesh {m.index} ({m.parent} -> {m.child}): gap {m.gap:.1f} pt" for m in lay.meshes]
    return out


def _cycles_crop_boxes(lay: CyclesLayout, offset: Point) -> dict[str, tuple]:
    out = {}
    for c in lay.cycles.values():
        out.update(cycle_crop_boxes(c, offset))
    return out


def _m1_problems(m1: M1Layout) -> list[str]:
    return [p for pl in m1.placed for p in check_labels(pl.mol.name, pl.group, pl.mol, pl.drawer)
            + check_lewis(pl.mol.name, pl.drawer) + check_line_end_dots(pl.mol.name, pl.drawer)]


_CYCLES = dict(field="cycles", root=lambda lay, name: lay.root, species=lambda lay: lay.species,
               records=cycles_records, problems=check_cycles, crop_boxes=_cycles_crop_boxes, report=_cycles_report)

KINDS: dict[str, Kind] = {
    "cycle": Kind(build=single, **_CYCLES),
    "cycles": Kind(build=build_cycles, **_CYCLES),
    "scheme": Kind("scheme", build_scheme, lambda lay, name: lay.root, lambda lay: lay.species, scheme_records,
                   lambda lay: check_scheme(lay) + check_mechanism(lay), scheme_crop_boxes, _scheme_report),
    "species": Kind("m1", lambda spec, base_dir, name: m1_layout(spec, base_dir),
                    lambda m1, name: Group(name, [p.group for p in m1.placed] + tag_groups(m1.tags)),
                    lambda m1: {p.name: p for p in m1.placed},
                    lambda m1, spec, offset: m1_records(m1, offset), _m1_problems,
                    lambda m1, offset: {}, lambda m1: _chair_lines({p.name: p for p in m1.placed})),
}


def figure_kind(spec: Spec) -> str:
    """The kind of figure a spec draws (module docstring): a key of KINDS."""
    if spec.cycle is not None:
        return "cycle"
    if spec.cycles is not None:
        return "cycles"
    return "scheme" if spec.steps else "species"


@dataclass
class Figure:
    spec: Spec
    kind: str  # a key of KINDS: "cycle" | "cycles" | "scheme" | "species"
    name: str  # the spec file's stem
    root: Group
    scheme: SchemeLayout | None = None
    cycles: CyclesLayout | None = None  # a single cycle too (kind "cycle")
    m1: M1Layout | None = None  # M1 species

    @property
    def placed(self) -> list[Placed] | None:
        """M1 species, in spec order (kind "species")."""
        return self.m1.placed if self.m1 is not None else None

    @property
    def layout(self) -> Any:
        """The kind's layout (the field KINDS names)."""
        return getattr(self, KINDS[self.kind].field)

    @property
    def cycle(self) -> CycleLayout | None:
        """A `cycle:` spec's one cycle (kind "cycle"), else None."""
        return self.cycles.single if self.cycles is not None else None

    @property
    def species(self) -> dict[str, Placed]:
        """name -> placed species, whatever the kind of figure."""
        return KINDS[self.kind].species(self.layout)

    def records(self, svg_offset: Point) -> CdxScheme:
        """The CDXML records, in the frame of the SVG that to_svg wrote with `svg_offset`."""
        return KINDS[self.kind].records(self.layout, self.spec, svg_offset)

    def cdxml(self, svg_offset: Point, warn: Callable[[str], None] = warn_stderr) -> str:
        """CDXML for the figure, in the frame of the SVG that to_svg wrote with `svg_offset`."""
        return to_cdxml(self.records(svg_offset), self.spec.preset, f"{self.name}.cdxml", warn)

    def problems(self) -> list[str]:
        """Geometry problems of the layout (validate.py prints them as "geometry: ...")."""
        return KINDS[self.kind].problems(self.layout)

    def crop_boxes(self, svg_offset: Point) -> dict[str, tuple]:
        """render.py --crops: name -> box in the SVG frame (crop_boxes)."""
        return species_crop_boxes(self.species, svg_offset) | KINDS[self.kind].crop_boxes(self.layout, svg_offset)

    def report(self) -> list[str]:
        """render.py's stderr lines about the layout: curved arrows' bows, chairs, cycles and meshes."""
        return KINDS[self.kind].report(self.layout)


def layout_figure(spec: Spec, path: Path) -> Figure:
    """Lay out a loaded spec; `path` is its file (its folder holds the molfiles, its stem names the figure)."""
    path = Path(path)
    kind = figure_kind(spec)
    k = KINDS[kind]
    lay = k.build(spec, path.parent, path.stem)
    return Figure(spec, kind, path.stem, k.root(lay, path.stem), **{k.field: lay})


def build_figure(path: Path) -> Figure:
    """Load and lay out the spec at `path` (module docstring)."""
    return layout_figure(load_spec(Path(path)), path)


def render_spec(path: Path) -> Group:
    """Scene for a spec file (build_figure)."""
    return build_figure(path).root


def spec_cdxml(path: Path, warn: Callable[[str], None] = warn_stderr) -> str:
    """What render.py writes as <stem>.cdxml for a spec (build_figure, Figure.cdxml)."""
    f = build_figure(path)
    return f.cdxml(svg_offset(f.root), warn)
