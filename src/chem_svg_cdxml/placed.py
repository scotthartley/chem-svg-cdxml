"""A species drawn and placed by a layout (layout.py, cycle.py): its group, molecule, Drawer
and the offset the layout added to its atom coordinates; and the text under it (Tag: its compound
number, then its caption lines). Also the M1 layout, species side by side (m1_placed, m1_layout)."""

from __future__ import annotations

from collections.abc import Collection
from dataclasses import dataclass, field
from pathlib import Path

from . import chem, richtext
from .chem import Molecule
from .draw_mol import Drawer
from .geometry import Point
from .loop import LoopRecord, draw_loop
from .preset import Preset, load_preset
from .row import center_under, face_plus_width, number_baseline
from .scene import Circle, Group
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
    loop: LoopRecord | None = None  # its propagation loop (loop.py), drawn in its group

    def translate(self, dx: float, dy: float) -> None:
        """Move the group and the records (ring centers, offset, loop) together."""
        self.group.translate(dx, dy)
        self.ring_centers = [(x + dx, y + dy) for x, y in self.ring_centers]
        self.offset = (self.offset[0] + dx, self.offset[1] + dy)
        if self.loop is not None:
            self.loop.translate(dx, dy)


def add_loop(p: Placed, spec: Spec, preset: Preset, side: str | None = None) -> None:
    """Draw the species' `loop` (if it has one, and not yet) beside it: on its own `side`, else
    `side`, else top (loop.draw_loop)."""
    sp = spec.species.get(p.name)
    lp = sp.loop if sp is not None else None
    if lp is None or p.loop is not None:
        return
    anchor = None
    if sum(1 for a in p.mol.atoms if a.radicals) == 1:  # the loop is the radical's: over its dot
        dots = [leaf.center for g in p.group.children if isinstance(g, Group) and g.id.endswith("-radicals")
                for leaf in g.leaves() if isinstance(leaf, Circle)]
        if dots:
            anchor = (sum(x for x, _ in dots) / len(dots), sum(y for _, y in dots) / len(dots))
    monomer = None
    if lp.smiles is not None:
        try:
            mol = chem.from_smiles(lp.smiles, f"{p.name}-loop", preset.lengths.bond_length, registry=spec.registry)
        except ValueError as e:
            raise ValueError(f"species {p.name}: loop smiles: {e}") from None
        monomer = (mol, Drawer(mol, preset))
    p.loop = draw_loop(p.name, p.group, lp.lines, lp.side or side or "top", lp.direction == "clockwise", preset,
                       spec.arrow_head, anchor, monomer)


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


@dataclass
class Tag:
    """The text under a species (C18): its bold compound number, then its caption lines (regular,
    richtext markup), each ink-centered on one x and stacked at richtext.line_pitch. Moves and
    measures as one block: the layouts put its first line's baseline on the row's number baseline
    (row.number_baseline) and center it under the species (row.center_under)."""
    number: richtext.Line | None = None
    caption: list[richtext.Line] = field(default_factory=list)

    @property
    def lines(self) -> list[richtext.Line]:
        return ([self.number] if self.number is not None else []) + self.caption

    @property
    def runs(self) -> list:
        return [r for ln in self.lines for r in ln.runs]

    @property
    def baseline(self) -> float:
        """Its first line's baseline (the row's number baseline)."""
        return self.lines[0].baseline

    def ink(self) -> tuple:
        return richtext.lines_box(self.lines)

    def shift(self, dx: float, dy: float = 0.0) -> None:
        for ln in self.lines:
            ln.shift(dx, dy)


def tag_groups(tags: dict[str, Tag], suffix: str = "") -> list[Group]:
    """The SVG groups of a layout's tags: `numbers<suffix>` (number-<name>) and `captions<suffix>`
    (caption-<name>), each only when some tag has one."""
    out = []
    numbers = [Group(f"number-{n}", t.number.runs) for n, t in tags.items() if t.number is not None]
    captions = [Group(f"caption-{n}", [r for ln in t.caption for r in ln.runs]) for n, t in tags.items() if t.caption]
    if numbers:
        out.append(Group(f"numbers{suffix}", numbers))
    if captions:
        out.append(Group(f"captions{suffix}", captions))
    return out


def make_tag(spec: Spec, name: str, preset: Preset) -> Tag | None:
    """The text under species `name` (Tag) at the origin, its first baseline y = 0 and every line's
    ink centered on x = 0; None when it has no number and no caption. Each layout places it."""
    number = (spec.numbers or {}).get(name)
    caption = spec.caption_lines(name)
    if number is None and not caption:
        return None
    size = preset.text.caption_size
    lines: list[richtext.Line] = []
    if number is not None:
        lines.append(richtext.layout_line(str(number), 0.0, 0.0, size, preset, f"number:{name}", style="bold"))
    base = 0.0
    for k, text in enumerate(caption, 1):
        ln = richtext.layout_line(text, 0.0, 0.0, size, preset, f"captions:{name}:{k}")
        if lines:
            base += richtext.line_pitch(lines[-1], ln, size, preset)
        ln.shift(0.0, base)
        lines.append(ln)
    for ln in lines:
        ink = ln.ink()
        ln.shift(-(ink[0] + ink[2]) / 2)
    return Tag(lines[0] if number is not None else None, lines[1:] if number is not None else lines)


def m1_drawers(spec: Spec, base_dir: Path) -> list[Drawer]:
    """M1: one Drawer per species, in spec order (not drawn yet)."""
    preset = load_preset(spec.preset)
    return [drawer(mol, preset, sp.show_lone_pairs) for sp, mol in zip(spec.species.values(), molecules(spec, base_dir))]


@dataclass
class M1Layout:
    """M1 species side by side (m1_layout) and the text under them (Tag, by species name)."""
    placed: list[Placed]
    tags: dict[str, Tag] = field(default_factory=dict)


def m1_placed(spec: Spec, base_dir: Path) -> list[Placed]:
    """M1: the species of m1_layout."""
    return m1_layout(spec, base_dir).placed


def m1_layout(spec: Spec, base_dir: Path) -> M1Layout:
    """M1: species side by side, layout.species_gap between ink boxes (default: the pitch a '+' between them
    would give, 2 x plus_gap + its width, so neighbouring structures don't read as one); each centered on its
    atom positions, not its ink, so charges and dots don't move it and like skeletons line up (inbox 2026-12-07).
    Each with its offset and Drawer (cdxml_writer reads them). Numbers and captions (Tag) as a scheme row's:
    on one baseline under the lowest ink, each centered under its species; a tag wider than its species
    widens its place in the row (C18)."""
    preset = load_preset(spec.preset)
    gap = spec.layout.species_gap
    if gap is None:
        gap = 2 * preset.scheme.plus_gap + face_plus_width(preset)
    out, x = M1Layout([]), 0.0
    for (name, sp), mol in zip(spec.species.items(), molecules(spec, base_dir)):
        p = place(name, mol, preset, sp.show_lone_pairs)
        add_loop(p, spec, preset)
        x0, _, x1, _ = p.group.bbox()
        tag = make_tag(spec, name, preset)
        if tag is not None:
            ink, tink = p.group.ink_bbox(), tag.ink()
            c, half = (ink[0] + ink[2]) / 2, (tink[2] - tink[0]) / 2
            x0, x1 = min(x0, c - half), max(x1, c + half)
            out.tags[name] = tag
        ys = [a.y for a in mol.atoms]
        p.translate(x - x0, -(min(ys) + max(ys)) / 2)
        x += (x1 - x0) + gap
        out.placed.append(p)
    if out.tags:
        bottom = max(p.group.ink_bbox()[3] for p in out.placed)
        base = number_baseline(bottom, list(out.tags.values()), preset)
        for p in out.placed:
            if p.name in out.tags:
                center_under(out.tags[p.name], p.group.ink_bbox(), base)
    return out
