"""A species drawn and placed by a layout (layout.py, cycle.py): its group, molecule, Drawer
and the offset the layout added to its atom coordinates; and its compound number's line. Also
the M1 layout, species side by side (m1_placed)."""

from __future__ import annotations

from collections.abc import Collection
from dataclasses import dataclass
from pathlib import Path

from . import richtext
from .chem import Molecule
from .draw_mol import Drawer
from .geometry import Point
from .preset import Preset, load_preset
from .row import face_plus_width
from .scene import Group
from .spec import Spec
from .species import molecules


@dataclass
class Placed:
    name: str
    group: Group
    mol: Molecule
    ring_centers: list[Point]
    offset: Point = (0.0, 0.0)  # added to mol atom coordinates by the layout
    drawer: Drawer | None = None  # labels and dots, in mol coordinates

    def translate(self, dx: float, dy: float) -> None:
        self.group.translate(dx, dy)
        self.shift(dx, dy)

    def shift(self, dx: float, dy: float) -> None:
        """Move the records (not the group: the layout moves groups with their row)."""
        self.ring_centers = [(x + dx, y + dy) for x, y in self.ring_centers]
        self.offset = (self.offset[0] + dx, self.offset[1] + dy)


def ring_centers(mol: Molecule) -> list[Point]:
    return [(sum(mol.atoms[i].x for i in r) / len(r), sum(mol.atoms[i].y for i in r) / len(r)) for r in mol.rings]


def drawer(mol: Molecule, preset: Preset, lone_pair_maps: Collection[int],
           tails: dict[int, dict[str, Point]] | None = None) -> Drawer:
    """A Drawer showing the lone pairs of the atoms whose map numbers are in lone_pair_maps."""
    return Drawer(mol, preset, show_lone_pairs={a.idx for a in mol.atoms if a.map in lone_pair_maps}, tails=tails)


def place(name: str, mol: Molecule, preset: Preset, lone_pair_maps: Collection[int],
          tails: dict[int, dict[str, Point]] | None = None) -> Placed:
    """The species drawn (group `name`) at its own coordinates."""
    d = drawer(mol, preset, lone_pair_maps, tails)
    return Placed(name, d.draw(name), mol, ring_centers(mol), drawer=d)


def number_line(spec: Spec, name: str, preset: Preset) -> richtext.Line:
    """The species' compound number (bold, caption size) at the origin; each layout places it."""
    return richtext.layout_line(str(spec.numbers[name]), 0.0, 0.0, preset.text.caption_size, preset,
                                f"number:{name}", style="bold")


def m1_drawers(spec: Spec, base_dir: Path) -> list[Drawer]:
    """M1: one Drawer per species, in spec order (not drawn yet)."""
    preset = load_preset(spec.preset)
    return [drawer(mol, preset, sp.show_lone_pairs) for sp, mol in zip(spec.species.values(), molecules(spec, base_dir))]


def m1_placed(spec: Spec, base_dir: Path) -> list[Placed]:
    """M1: species side by side, layout.species_gap between ink boxes (default: the pitch a '+' between them
    would give, 2 x plus_gap + its width, so neighbouring structures don't read as one); each centered on its
    atom positions, not its ink, so charges and dots don't move it and like skeletons line up (inbox 2026-12-07).
    Each with its offset and Drawer (cdxml_writer reads them)."""
    preset = load_preset(spec.preset)
    gap = spec.layout.species_gap
    if gap is None:
        gap = 2 * preset.scheme.plus_gap + face_plus_width(preset)
    out, x = [], 0.0
    for (name, sp), mol in zip(spec.species.items(), molecules(spec, base_dir)):
        p = place(name, mol, preset, sp.show_lone_pairs)
        x0, _, x1, _ = p.group.bbox()
        ys = [a.y for a in mol.atoms]
        p.translate(x - x0, -(min(ys) + max(ys)) / 2)
        x += (x1 - x0) + gap
        out.append(p)
    return out
