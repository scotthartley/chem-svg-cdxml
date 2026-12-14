"""A spec file as a figure: the one place that decides what kind of spec it is.

- cycle: a catalytic cycle (cycle.build_cycle), when the spec has `cycle:`;
- cycles: interacting cycles (cycles.build_cycles), when it has `cycles:`;
- scheme: an M2 scheme or M3/M4 mechanism (layout.build_scheme), when it has `steps:`;
- species: M1 species side by side (placed.m1_placed) otherwise.

The SVG is the figure's root (svg_writer.to_svg); its CDXML (Figure.cdxml) comes from the same
layout, in the SVG's frame.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from .cdxml_writer import cycle_records, cycles_records, scheme_records, species_records, to_cdxml, warn_stderr
from .cycle import CycleLayout, build_cycle
from .cycles import CyclesLayout, build_cycles
from .geometry import Point
from .layout import SchemeLayout, build_scheme
from .placed import Placed, m1_placed
from .scene import Group
from .spec import Spec, load_spec
from .svg_writer import svg_offset


@dataclass
class Figure:
    spec: Spec
    kind: str  # "cycle" | "cycles" | "scheme" | "species"
    name: str  # the spec file's stem
    root: Group
    scheme: SchemeLayout | None = None
    cycle: CycleLayout | None = None
    cycles: CyclesLayout | None = None
    placed: list[Placed] | None = None  # M1 species

    @property
    def species(self) -> dict[str, Placed]:
        """name -> placed species, whatever the kind of figure."""
        if self.cycle is not None:
            return self.cycle.species
        if self.cycles is not None:
            return self.cycles.species
        if self.scheme is not None:
            return self.scheme.species
        return {p.name: p for p in self.placed or []}

    def cdxml(self, svg_offset: Point, warn: Callable[[str], None] = warn_stderr) -> str:
        """CDXML for the figure, in the frame of the SVG that to_svg wrote with `svg_offset`."""
        if self.cycle is not None:
            records = cycle_records(self.cycle, self.spec, svg_offset)
        elif self.cycles is not None:
            records = cycles_records(self.cycles, self.spec, svg_offset)
        elif self.scheme is not None:
            records = scheme_records(self.scheme, self.spec, svg_offset)
        else:
            records = species_records(self.placed, svg_offset)
        return to_cdxml(records, self.spec.preset, f"{self.name}.cdxml", warn)


def build_figure(path: Path) -> Figure:
    """Lay out the spec at `path` (module docstring)."""
    path = Path(path)
    spec = load_spec(path)
    if spec.cycle is not None:
        cyc = build_cycle(spec, path.parent, path.stem)
        return Figure(spec, "cycle", path.stem, cyc.root, cycle=cyc)
    if spec.cycles is not None:
        cys = build_cycles(spec, path.parent, path.stem)
        return Figure(spec, "cycles", path.stem, cys.root, cycles=cys)
    if spec.steps:
        lay = build_scheme(spec, path.parent, path.stem)
        return Figure(spec, "scheme", path.stem, lay.root, scheme=lay)
    placed = m1_placed(spec, path.parent)
    return Figure(spec, "species", path.stem, Group(path.stem, [p.group for p in placed]), placed=placed)


def render_spec(path: Path) -> Group:
    """Scene for a spec file (build_figure)."""
    return build_figure(path).root


def spec_cdxml(path: Path, warn: Callable[[str], None] = warn_stderr) -> str:
    """What render.py writes as <stem>.cdxml for a spec (build_figure, Figure.cdxml)."""
    f = build_figure(path)
    return f.cdxml(svg_offset(f.root), warn)
