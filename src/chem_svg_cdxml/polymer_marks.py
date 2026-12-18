"""A polymer's marks on the drawn Molecule (style-spec.md §17; polymer_x1.0): brackets, subscripts,
slashes and stretched crossing bonds.

finish() works on the drawn Molecule (pt), where label ink is known. Rules (§17), from
polymer_x1.0, whose brackets were placed by eye; round values in preset.polymer:
- A bracket crosses its crossing bond at the bond's midpoint (measured 0.44-0.52 of 14.4 pt)
  when that leaves min_gap_x to the enclosed ink. Otherwise the bond is stretched to
  crossing_stretch x bond_length keeping its rise (28.8 pt at 14.5 deg; the reference's at 15.0) and the
  bracket goes as far beyond the ink as the pair's other bracket at its midpoint (within
  min_gap_x..gap_x; else gap_x), the bond reaching at least half its old run past it.
- A random copolymer's bonds between units are crossing_stretch x long too, with a slash across
  their middle (slash_length, slash_angle clockwise from the bond); one bracket pair round all
  units, `ratio` centered below. Where a unit's label meets the next unit's ink across a slashed
  bond, upright pendant branches are mirrored about their bond to the backbone (_unclash_pendants).
- A block copolymer has a bracket pair per unit; on a junction bond the two brackets are
  block_gap apart (more if the left subscript needs it), each placed from its own block. A
  `bracket: false` unit between blocks has none: the brackets beside it take the end-group rule.
- Both brackets of the polymer reach from the highest enclosed ink (or crossing point) less
  gap_above to the lowest plus gap_below; the lip is lip_per_height x the bar (ChemDraw's).
- The subscript (n, m, 10, n-1: letters italic) sits label_dx right of each ']', its baseline
  label_drop below the bracket's bottom.

Several polymeric segments (style-spec.md §17.2, polymer_2_x1.0): a unit's repeats' crossing bonds are
stretched and their brackets (RepeatMarks, round by default: brackets.bar_bracket) placed by
_place_repeats / _repeat_marks before the unit's own, whose ink includes them. A crosslinked chain is
finished on its own (finish).

stretch_bond() is the general per-bond length override (spec bond_lengths). On a polymer, a
bond_lengths bond between segments (a junction or crossing bond) goes to finish() instead: it keeps
its rise, as a crossing_stretch bond does, and replaces crossing_stretch for that bond.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

from . import chem, richtext
from .decorations import subscript_runs
from .draw_mol import Drawer
from .geometry import Point, add, box_gap, length, mul, segment_box_dist, segment_distance, sub, union_box, unit
from .graph import reach
from .preset import Preset


# --------------------------------------------------------------------------- drawn geometry


@dataclass
class BracketPair:
    """One pair of repeat-unit brackets, in molecule coordinates: the bars' stroke centers x, the
    lips' top and bottom, the subscript, the enclosed atoms and the crossing bonds (bond idx,
    inner atom idx), left then right. `chain`: 1 on a crosslinked chain; `group`: the index of the pair
    whose CDXML <bracketedgroup> this one joins (a crosslink's two chains with one subscript), None for its own."""
    x: tuple[float, float]
    top: float
    bottom: float
    label: str
    atoms: list[int]
    crossing: list[tuple[int, int]]
    label_origin: Point = (0.0, 0.0)
    chain: int = 0
    group: int | None = None
    full: tuple[float, float] = (0.0, 0.0)  # top and bottom before _clear_link_branch
    own: tuple[float, float] = (0.0, 0.0)  # the highest and lowest y of its own ink (without a link branch)

    def shifted(self, d: Point) -> "BracketPair":
        return replace(self, x=(self.x[0] + d[0], self.x[1] + d[0]), top=self.top + d[1], bottom=self.bottom + d[1],
                       label_origin=add(self.label_origin, d), full=(self.full[0] + d[1], self.full[1] + d[1]),
                       own=(self.own[0] + d[1], self.own[1] + d[1]))


@dataclass
class RepeatMarks:
    """A repeat inside a unit (style-spec.md §17.2): its two brackets as bars p0 -> p1, the content on the left of
    p0 -> p1 (y down; ChemDraw's BoundingBox), the near one (head or stem side) first; their shape (round |
    square), the subscript and its origin (on the far bracket), the repeat's atoms, its crossing bonds (bond
    idx, inner atom idx) near first, the pair it is nested in (index into PolymerMarks.pairs; None for a graft,
    written on its own as polymer_2_x1.0's) and whether it is a graft."""
    bars: list[tuple[Point, Point]]
    shape: str
    label: str
    atoms: list[int]
    crossing: list[tuple[int, int]]
    label_origin: Point
    nested_in: int | None
    graft: bool

    def shifted(self, d: Point) -> "RepeatMarks":
        return replace(self, bars=[(add(a, d), add(b, d)) for a, b in self.bars], label_origin=add(self.label_origin, d))


@dataclass
class PolymerMarks:
    """What a polymer draws besides its atoms and bonds (Molecule.polymer), in molecule coordinates."""
    kind: str
    pairs: list[BracketPair]
    slashes: list[tuple[int, Point, Point]] = field(default_factory=list)  # (bond idx, end, end)
    ratio: str | None = None
    ratio_origin: Point = (0.0, 0.0)  # its first glyph origin and baseline
    repeats: list[RepeatMarks] = field(default_factory=list)  # repeats inside units (nested, grafts)
    extra_ratios: list[tuple[str, Point]] = field(default_factory=list)  # a crosslinked chain's ratio

    def shifted(self, d: Point) -> "PolymerMarks":
        return replace(self, pairs=[pr.shifted(d) for pr in self.pairs],
                       slashes=[(bi, add(a, d), add(b, d)) for bi, a, b in self.slashes],
                       ratio_origin=add(self.ratio_origin, d), repeats=[r.shifted(d) for r in self.repeats],
                       extra_ratios=[(t, add(o, d)) for t, o in self.extra_ratios])


def _shift_from(m: chem.Molecule, seg: dict[int, int], s: int, dx: float) -> None:
    for a in m.atoms:  # seg holds one chain's atoms (a crosslinked chain moves on its own)
        if seg.get(a.idx, -1) >= s:
            a.x += dx


def _stretch_level(m: chem.Molecule, seg: dict[int, int], i: int, j: int, new_len: float) -> None:
    """Make bond i-j (j right of i, in the next segment) new_len long, keeping its rise: the
    segments from j's on move along x."""
    a, b = m.atoms[i], m.atoms[j]
    rise = b.y - a.y
    run = math.sqrt(max(new_len ** 2 - rise ** 2, 0.0))
    _shift_from(m, seg, seg[j], a.x + run - b.x)


def _ink(m: chem.Molecule, preset: Preset, atoms: set[int]) -> tuple:
    """Ink of the atoms' labels and of the bonds between them (their drawn lines and polygons)."""
    d = Drawer(m, preset)
    hw = preset.lengths.line_width / 2
    boxes = []
    for b in m.bonds:
        if b.a not in atoms or b.b not in atoms:
            continue
        g = d.bond_geometry(b)
        for i in (b.a, b.b):  # the main line (drawn as chains), to the atom or its label
            if i not in d.labels:
                x, y = m.atoms[i].p
                boxes.append((x - hw, y - hw, x + hw, y + hw))
        for v, u0, u1 in g.lines:
            p, q = g.frame.at(u0, v), g.frame.at(u1, v)
            boxes.append((min(p[0], q[0]) - hw, min(p[1], q[1]) - hw, max(p[0], q[0]) + hw, max(p[1], q[1]) + hw))
        if g.polygon:
            xs, ys = [p[0] for p in g.polygon], [p[1] for p in g.polygon]
            boxes.append((min(xs), min(ys), max(xs), max(ys)))
    for i in atoms:
        if i in d.labels:
            boxes += [r.bbox() for r in d.labels[i].runs if r.bbox()]
    if not boxes:  # a one-atom unit drawn bare (*C*): its point
        boxes = [(m.atoms[i].x - hw, m.atoms[i].y - hw, m.atoms[i].x + hw, m.atoms[i].y + hw) for i in atoms]
    return union_box(boxes)


def _unit_path(m: chem.Molecule, seg: dict[int, int], s: int) -> list[int]:
    """Unit s's backbone: its atoms from the one bonded to segment s - 1 to the one bonded to s + 1."""
    ends = []
    for t in (s - 1, s + 1):
        ends.append(next((b.a if seg.get(b.a) == s else b.b) for b in m.bonds if {seg.get(b.a), seg.get(b.b)} == {s, t}))
    prev = {ends[0]: ends[0]}
    queue = [ends[0]]
    while queue:
        u = queue.pop(0)
        for w, _ in m.neighbors(u):
            if seg.get(w) == s and w not in prev:
                prev[w] = u
                queue.append(w)
    path = [ends[1]]
    while path[-1] != ends[0]:
        path.append(prev[path[-1]])
    return path[::-1]


def _pendants(m: chem.Molecule, seg: dict[int, int], s: int) -> list[tuple[float, set[int]]]:
    """Unit s's pendant branches that hang straight up or down from its backbone and can be
    mirrored left to right: (x of the backbone atom, the branch's atoms). A branch with a wedge or
    hash from one of its atoms, or one that meets the backbone again (a ring), is left out."""
    path = _unit_path(m, seg, s)
    on = set(path)
    hw = 1e-3 * chem.STANDARD_BOND
    out = []
    for i in path:
        for j, _ in m.neighbors(i):
            if j in on or seg.get(j) != s or abs(m.atoms[j].x - m.atoms[i].x) > hw:
                continue
            br = chem.molecule_side_of(m, j, i)
            if br & on or any(b.stereo and b.a in br for b in m.bonds) or any(k not in seg for k in br):
                continue
            out.append((m.atoms[i].x, br))
    return out


def _clearance(m: chem.Molecule, preset: Preset, seg: dict[int, int], s: int) -> float:
    """The least distance from a label of unit s to the ink of unit s + 1, or the other way round
    (labels to labels and to bond lines; 0 where they meet)."""
    d = Drawer(m, preset)
    hw = preset.lengths.line_width / 2

    def ink(t):
        atoms = {i for i, k in seg.items() if k == t}
        labels = [r.bbox() for i in atoms if i in d.labels for r in d.labels[i].runs if r.bbox()]
        lines = []
        for b in m.bonds:
            if b.a in atoms and b.b in atoms:
                g = d.bond_geometry(b)
                lines += [(g.frame.at(u0, v), g.frame.at(u1, v)) for v, u0, u1 in g.lines]
                if g.polygon:
                    lines += list(zip(g.polygon, g.polygon[1:] + g.polygon[:1]))
        return labels, lines

    def gap(one, other):
        labels, _ = one
        o_labels, o_lines = other
        return min([box_gap(a, b) for a in labels for b in o_labels]
                   + [max(segment_box_dist(p, q, a) - hw, 0.0) for a in labels for p, q in o_lines], default=math.inf)

    a, b = ink(s), ink(s + 1)
    return min(gap(a, b), gap(b, a))


def _unclash_pendants(m: chem.Molecule, seg: dict[int, int], n: int, preset: Preset) -> None:
    """A random copolymer whose neighboring units' labels meet across a slashed bond (issues
    2026-12-07: the amide's NH2 on the acrylic acid's HO): its units' upright pendant branches
    mirrored left to right, each about its bond to the backbone, as few as clear every junction,
    keeping the arrangement with the most room (fewest junctions still meeting, then the largest
    least clearance, then fewest mirrored units). Nothing changes when no labels meet."""
    junctions = range(1, n)
    if all(_clearance(m, preset, seg, k) > 0 for k in junctions):
        return
    flippable = [s for s in range(1, n + 1) if _pendants(m, seg, s)]
    if len(flippable) > 6:
        flippable = flippable[:6]
    home = {a.idx: a.x for a in m.atoms}

    def mirror(units):
        for s in units:
            for x0, br in _pendants(m, seg, s):
                for i in br:
                    m.atoms[i].x = 2 * x0 - m.atoms[i].x

    best = None
    for mask in range(1 << len(flippable)):
        units = [s for b, s in enumerate(flippable) if mask >> b & 1]
        mirror(units)
        gaps = [_clearance(m, preset, seg, k) for k in junctions]
        score = (sum(g <= 0 for g in gaps), -min(gaps), len(units))
        if best is None or score < best[0]:
            best = (score, units)
        for a in m.atoms:
            a.x = home[a.idx]
    mirror(best[1])


def _bond_idx(m: chem.Molecule, i: int, j: int) -> int:
    return next(b.idx for b in m.bonds if {b.a, b.b} == {i, j})


def label_advance(text: str, preset: Preset) -> float:
    return richtext.layout_line(subscript_runs(text), 0.0, 0.0, preset.polymer.label_size, preset).advance


def finish(m: chem.Molecule, p, preset: Preset, lengths: dict[frozenset[int], float] | None = None) -> chem.Molecule:
    """Stretch the crossing bonds and place the brackets, subscripts, slashes and ratio (module
    docstring) on a drawn polymer Molecule; returns it with Molecule.polymer set. lengths: the
    spec's bond_lengths on bonds between segments ({atom idx pair}: factor), each made that long
    first, keeping its rise, and used in place of crossing_stretch wherever that bond is stretched.
    A crosslinked chain (p.crosslink) is finished on its own, then put back one link bond below its
    link atom, its brackets at least gap_x below the first chain's (style-spec.md §17.2)."""
    lengths = lengths or {}
    if p.crosslink is None:
        m.polymer = _finish_chain(m, p, preset, lengths, 0)
        return m
    link = next(b for b in m.bonds if m.atoms[b.a].chain != m.atoms[b.b].chain)
    a, b = (link.a, link.b) if m.atoms[link.a].chain == 0 else (link.b, link.a)
    first = _finish_chain(m, p, preset, lengths, 0, link_atom=a)
    second = _finish_chain(m, p.crosslink.polymer, preset, lengths, 1, link_atom=b)
    # the second chain's link atom one bond straight below the first's; then lower while its brackets come within
    # gap_x of the first's brackets or link branch, or its link branch within gap_x of the first's brackets
    L = preset.lengths.bond_length
    d = (m.atoms[a].x - m.atoms[b].x, m.atoms[a].y + L - m.atoms[b].y)
    g = preset.polymer.gap_x
    top2, bottom1 = min(pr.top for pr in second.pairs), max(pr.bottom for pr in first.pairs)
    need = [bottom1 + g - (top2 + d[1])]
    for chain, link_atom, sign in ((0, a, 1), (1, b, -1)):
        seg = {at.idx: at.seg for at in m.atoms if at.chain == chain}
        br = _link_branch(m, seg, link_atom)
        if br:
            box = _ink(m, preset, br)
            need.append(box[3] + g - (top2 + d[1]) if chain == 0 else bottom1 + g - (box[1] + d[1]))
    d = (d[0], d[1] + max(0.0, *need))
    for at in m.atoms:
        if at.chain == 1:
            at.x, at.y = at.x + d[0], at.y + d[1]
    second = second.shifted(d)
    aligned = _align_pairs(m, preset, first, second, (a, b))
    _center_link_branch(m, preset, first, second, a, b)
    off = len(first.pairs)
    # aligned chains share one <bracketedgroup> (four brackets, polymer_2_x1.0) in the link's column if their
    # subscripts match: there the two chains' atoms are joined through the link. ChemDraw splits a shared group in
    # any other column into one per chain (gate phase 20, round 3)
    col = next((k for k, pr in enumerate(first.pairs) if a in pr.atoms), None)
    pairs = first.pairs + [replace(pr, chain=1, group=k if aligned and k == col and pr.label == first.pairs[k].label
                                   else None) for k, pr in enumerate(second.pairs)]
    repeats = first.repeats + [replace(r, nested_in=None if r.nested_in is None else r.nested_in + off)
                               for r in second.repeats]
    extra = first.extra_ratios + ([(second.ratio, second.ratio_origin)] if second.ratio else []) + second.extra_ratios
    m.polymer = PolymerMarks(p.kind, pairs, first.slashes + second.slashes, first.ratio, first.ratio_origin,
                             repeats, extra)
    return m


def _center_link_branch(m: chem.Molecule, preset: Preset, first: "PolymerMarks", second: "PolymerMarks", a: int,
                        b: int) -> None:
    """The first chain's link branch moved down between the chains so its bond from the backbone and the link bond
    are as long (user 2026-12-18: the DVB ring, MBAm), when both are straight down; each chain's lips are then kept
    clear of it again (_clear_link_branch, the second chain's top too). Left where it was if a lip can't be."""
    seg = {at.idx: at.seg for at in m.atoms if at.chain == 0}
    branch = _link_branch(m, seg, a)
    if not branch:
        return
    stems = [(i, w) for i in branch for w, _ in m.neighbors(i) if w in seg and w not in branch]
    if len(stems) != 1:
        return
    top, stem = stems[0]
    if abs(m.atoms[top].x - m.atoms[stem].x) > 1e-6 or m.atoms[top].y < m.atoms[stem].y:
        return
    t = (math.dist(m.atoms[a].p, m.atoms[b].p) - math.dist(m.atoms[top].p, m.atoms[stem].p)) / 2
    if t < 1e-6:
        return
    saved = [(pr, pr.top, pr.bottom, pr.label_origin) for pr in first.pairs + second.pairs]
    for i in branch:
        m.atoms[i].y += t
    clear = True
    for marks, sign in ((first, 1), (second, -1)):
        for pr in marks.pairs:
            if sign > 0 and not branch & set(pr.atoms):
                continue
            pr.top, pr.bottom = pr.full
            clear = _clear_link_branch(m, preset, pr, branch, sign) and clear
            pr.label_origin = (pr.label_origin[0], pr.bottom + preset.polymer.label_drop)
    if not clear:
        for i in branch:
            m.atoms[i].y -= t
        for pr, t0, b0, lo in saved:
            pr.top, pr.bottom, pr.label_origin = t0, b0, lo


def _align_pairs(m: chem.Molecule, preset: Preset, first: "PolymerMarks", second: "PolymerMarks",
                 links: tuple[int, int]) -> bool:
    """Line up the crosslinked chains' brackets in columns, as polymer_2_x1.0's (x 238 / 238, 327 / 327.75), when
    both have as many pairs and the link joins the same column (a block copolymer's k-th block to the other's); else
    leave them and return False. Columns go outward from the link's, which stays put (its bond straight down). A
    bracket facing outward slides out along its crossing bond to the outer one (the reference's crossing points
    0.57-0.73 along the bond): at a chain end, where it would come within gap_x of the ink beyond the bond (a bare
    end's point, an end group), the atoms beyond move out, the bond lengthened with its rise kept; between blocks,
    the rest of the chain beyond moves with it. A bracket facing the link's column moves out with its block and the
    rest of the chain beyond, the junction bond lengthened (style-spec.md §17.2)."""
    n = len(first.pairs)
    both = ((first, 0), (second, 1))
    cols = [next((k for k, pr in enumerate(mk.pairs) if at in pr.atoms), None) for (mk, _), at in zip(both, links)]
    if len(second.pairs) != n or cols[0] is None or cols[0] != cols[1]:
        return False
    c = cols[0]
    g = preset.polymer.gap_x
    segs = [{at.idx: at.seg for at in m.atoms if at.chain == chain} for chain in (0, 1)]

    def span(marks: "PolymerMarks", chain: int, k: int) -> tuple[int, int]:
        ss = [segs[chain][i] for i in marks.pairs[k].atoms]
        return min(ss), max(ss)

    def move(marks: "PolymerMarks", chain: int, keep, dx: float) -> None:
        """The chain's atoms in the segments `keep` accepts moved dx, with their pairs and repeats."""
        for i, s in segs[chain].items():
            if keep(s):
                m.atoms[i].x += dx
        for k, pr in enumerate(marks.pairs):
            if keep(span(marks, chain, k)[0]):
                marks.pairs[k] = pr.shifted((dx, 0.0))
        marks.repeats = [r.shifted((dx, 0.0)) if keep(segs[chain][r.atoms[0]]) else r for r in marks.repeats]

    def slide(marks: "PolymerMarks", chain: int, k: int, side: int, target: float) -> None:
        pr = marks.pairs[k]
        dx = target - pr.x[side]
        lo, hi = span(marks, chain, k)
        if side == 0 and k > 0:
            move(marks, chain, lambda s: s < lo, dx)
        elif side == 1 and k < n - 1:
            move(marks, chain, lambda s: s > hi, dx)
        else:  # a chain end
            bi, inner = pr.crossing[side]
            bd = m.bonds[bi]
            outer = bd.b if bd.a == inner else bd.a
            beyond = _side(m, outer, inner, set(segs[chain]))
            box = _ink(m, preset, beyond)
            room = (box[0] - g - target) if side == 1 else (target - (box[2] + g))
            if room < 0:
                for i in beyond:
                    m.atoms[i].x += (1 if side == 1 else -1) * -room
        pr = marks.pairs[k]
        x = list(pr.x)
        x[side] = target
        cx_old = (pr.x[0] + pr.x[1]) / 2
        marks.pairs[k] = replace(pr, x=tuple(x), label_origin=(pr.label_origin[0] + (dx if side == 1 else 0.0),
                                                               pr.label_origin[1]))
        shift = (x[0] + x[1]) / 2 - cx_old  # the ratio stays centered under its brackets
        if marks.ratio:
            marks.ratio_origin = (marks.ratio_origin[0] + shift, marks.ratio_origin[1])

    def step(k: int, side: int, out: int) -> None:
        """Column k's left (0) or right (1) brackets lined up at the outer one (out: -1 left, 1 right)."""
        xs = [mk.pairs[k].x[side] for mk, _ in both]
        target = min(xs) if out < 0 else max(xs)
        for marks, chain in both:
            dx = target - marks.pairs[k].x[side]
            if abs(dx) < 1e-9:
                continue
            if (side == 1) == (out > 0):
                slide(marks, chain, k, side, target)
            else:
                lo, hi = span(marks, chain, k)
                move(marks, chain, (lambda s: s <= hi) if out < 0 else (lambda s: s >= lo), dx)

    step(c, 0, -1)
    step(c, 1, 1)
    for k in range(c + 1, n):
        step(k, 0, 1)
        step(k, 1, 1)
    for k in range(c - 1, -1, -1):
        step(k, 1, -1)
        step(k, 0, -1)
    return True


def _side(m: chem.Molecule, start: int, block: int, allowed: set[int]) -> set[int]:
    """Atoms of `allowed` reached from `start` without entering `block` (one chain's molecule_side_of)."""
    return reach(start, lambda u: (w for w, _ in m.neighbors(u)), lambda u, w: w != block and w in allowed)


def _repeat_sets(m: chem.Molecule, chain: int) -> dict[int, list[int]]:
    out: dict[int, list[int]] = {}
    for a in m.atoms:
        if a.rep is not None and a.chain == chain:
            out.setdefault(a.rep, []).append(a.idx)
    return out


def _round_sagitta(chord: float, preset: Preset) -> float:
    r = preset.polymer.round_radius_per_chord * chord
    return r - math.sqrt(max(r * r - chord * chord / 4, 0.0))


def bar_ink(p0: Point, p1: Point, shape: str, preset: Preset) -> tuple:
    """The ink box of a bracket on bar p0 -> p1 (content on its left, y down): a square one's bar and lips
    (lip_per_height x its length), a round one's arc bulging away from the content."""
    hw = preset.bracket.stroke_width / 2
    u = unit(sub(p1, p0))
    n = (-u[1], u[0])  # toward the content
    c = length(sub(p1, p0))
    if shape == "round":
        sag = _round_sagitta(c, preset)
        apex = add(mul(add(p0, p1), 0.5), mul(n, -sag))
        pts = [p0, p1, apex]
    else:
        lip = preset.polymer.lip_per_height * c
        pts = [p0, p1, add(p0, mul(n, lip)), add(p1, mul(n, lip))]
    xs, ys = [q[0] for q in pts], [q[1] for q in pts]
    return (min(xs) - hw, min(ys) - hw, max(xs) + hw, max(ys) + hw)


def _repeat_marks(m: chem.Molecule, preset: Preset, atoms: list[int], crossing: list[tuple[int, int]], spec,
                  graft: bool, axis: Point) -> "RepeatMarks":
    """A repeat's brackets from the atoms' current places (style-spec.md §17.2): bars gap_x beyond the repeat's ink
    along the chain (`axis`: +x on the backbone, the graft's direction for a graft), reaching round_reach (round) or
    gap_above / gap_below (square) past the ink and the crossing points across it; the subscript label_dx out from
    the far bracket's end, label_drop past it (a graft's: label_dx in from its +x end, label_drop + 0.65 x
    label_size below the bar, polymer_2_x1.0's)."""
    pp = preset.polymer
    box = _ink(m, preset, set(atoms))
    near, far = crossing  # (bond idx, inner atom): near the head or stem first
    ax = abs(axis[0]) > abs(axis[1])  # along x
    lo, hi = (box[0], box[2]) if ax else (box[1], box[3])
    if (axis[0] if ax else axis[1]) < 0:
        lo, hi = hi, lo
    sgn = 1.0 if (axis[0] if ax else axis[1]) > 0 else -1.0
    t_near, t_far = lo - sgn * pp.gap_x, hi + sgn * pp.gap_x  # bar positions along the axis
    across = [box[1], box[3]] if ax else [box[0], box[2]]
    for (bi, inner), t in ((near, t_near), (far, t_far)):
        bd = m.bonds[bi]
        pa, pb = m.atoms[bd.a].p, m.atoms[bd.b].p
        k = 0 if ax else 1
        f = (t - pa[k]) / (pb[k] - pa[k]) if abs(pb[k] - pa[k]) > 1e-9 else 0.5
        across.append(pa[1 - k] + f * (pb[1 - k] - pa[1 - k]))
    if spec.shape == "round":
        r0, r1 = pp.round_reach, pp.round_reach
    else:
        r0, r1 = pp.gap_above, pp.gap_below
    c0, c1 = min(across) - r0, max(across) + r1
    if ax:  # vertical bars: '(' bottom -> top, ')' top -> bottom
        bars = [((t_near, c1), (t_near, c0)), ((t_far, c0), (t_far, c1))] if sgn > 0 else \
            [((t_near, c0), (t_near, c1)), ((t_far, c1), (t_far, c0))]
    else:  # horizontal bars across a graft: content between them
        bars = [((c0, t_near), (c1, t_near)), ((c1, t_far), (c0, t_far))] if sgn > 0 else \
            [((c1, t_near), (c0, t_near)), ((c0, t_far), (c1, t_far))]
    if ax:
        origin = (t_far + sgn * pp.label_dx, c1 + pp.label_drop)
    else:
        origin = (c1 - pp.label_dx, t_far + sgn * (pp.label_drop + GRAFT_LABEL_DROP * pp.label_size) if sgn > 0
                  else t_far - pp.label_drop)
    return RepeatMarks(bars, spec.shape, str(spec.label), sorted(atoms), [near, far], origin, None, graft)


FREE_END_CLEAR = 0.5  # pt (chosen on the 0.5 grid; the reference's 0.07): a graft pair's bracket ends this far above the free end
GRAFT_LABEL_DROP = 0.65  # x label_size, past label_drop: polymer_2_x1.0's m, 6.89 below its graft's far bar (by eye)


def _place_repeats(m: chem.Molecule, preset: Preset, seg: dict[int, int], p, chain: int,
                   lengths: dict[frozenset[int], float]) -> list[tuple[list[int], list[tuple[int, int]], object, bool, Point]]:
    """Stretch each repeat's crossing bonds (crossing_stretch x, the rise across the chain kept; the far side
    moves), and move the atoms beyond a bracket that comes within min_gap_x of them (style-spec.md §17.2).
    Returns each repeat's (atoms, crossing bonds near first, spec, graft, axis) for _repeat_marks."""
    pp = preset.polymer
    L = preset.lengths.bond_length
    mine = set(seg)
    specs = [r for u in p.units for r in u.repeats]
    sets = _repeat_sets(m, chain)
    out = []
    for (rid, atoms), spec in zip(sorted(sets.items()), specs):
        A = set(atoms)
        crossing = [(b.idx, b.a if b.a in A else b.b) for b in m.bonds if (b.a in A) != (b.b in A)
                    and b.a in mine and b.b in mine]
        s = seg[atoms[0]]
        path = set(_unit_path(m, seg, s))
        graft = not (A & path)
        if graft:
            def far_side(c):
                bd = m.bonds[c[0]]
                o = bd.b if bd.a == c[1] else bd.a
                return _side(m, o, c[1], mine)
            crossing.sort(key=lambda c: all(seg.get(k) == s for k in far_side(c)))  # the stem's first
            o_stem = (lambda bd, i: bd.b if bd.a == i else bd.a)(m.bonds[crossing[0][0]], crossing[0][1])
            o_free = (lambda bd, i: bd.b if bd.a == i else bd.a)(m.bonds[crossing[1][0]], crossing[1][1])
            d = sub(m.atoms[o_free].p, m.atoms[o_stem].p)
            axis = (0.0, 1.0 if d[1] > 0 else -1.0) if abs(d[1]) >= abs(d[0]) else (1.0 if d[0] > 0 else -1.0, 0.0)
        else:
            crossing.sort(key=lambda c: m.atoms[(lambda bd: bd.b if bd.a == c[1] else bd.a)(m.bonds[c[0]])].x)
            axis = (1.0, 0.0)
        k = 0 if abs(axis[0]) > 0 else 1
        for idx, (bi, inner) in enumerate(crossing):
            bd = m.bonds[bi]
            outer = bd.b if bd.a == inner else bd.a
            # the moving end: the repeat's side for the near bond, the outside for the far one
            fixed, mover = (outer, inner) if idx == 0 else (inner, outer)
            want = lengths.get(frozenset((bd.a, bd.b)), pp.crossing_stretch) * L
            have = length(sub(m.atoms[outer].p, m.atoms[inner].p))
            if have >= want - 1e-9:
                continue
            pf, pm = m.atoms[fixed].p, m.atoms[mover].p
            rise = pm[1 - k] - pf[1 - k]
            run = math.sqrt(max(want ** 2 - rise ** 2, 0.0)) * (1 if pm[k] >= pf[k] else -1)
            delta = (pf[k] + run) - pm[k]
            for i in _side(m, mover, fixed, mine):
                if k == 0:
                    m.atoms[i].x += delta
                else:
                    m.atoms[i].y += delta
        # clearance: the atom outside each crossing bond keeps min_gap_x from the bracket's ink
        rm = _repeat_marks(m, preset, atoms, crossing, spec, graft, axis)
        sgn = axis[k]
        for idx, ((bi, inner), bar) in enumerate(zip(crossing, rm.bars)):
            bd = m.bonds[bi]
            outer = bd.b if bd.a == inner else bd.a
            near_atoms = {outer}
            if graft and idx == 0:  # the near bracket clears the rest of its unit (the backbone's low vertices, whose
                # rise stretching keeps, and a linker to the graft) and the junction atoms beside it
                inside = _side(m, inner, outer, mine)
                near_atoms = ({i for i in mine if seg[i] == s} - inside) | {
                    w for i in path for w, _ in m.neighbors(i) if seg.get(w) is not None and seg[w] != s}
            ob = _ink(m, preset, near_atoms)
            bb = bar_ink(*bar, spec.shape, preset)
            if idx == 0:  # the outside lies before the bar along the axis
                need = (ob[2 + k] + pp.min_gap_x - bb[k]) if sgn > 0 else (bb[2 + k] + pp.min_gap_x - ob[k])
            else:
                need = (bb[2 + k] + pp.min_gap_x - ob[k]) if sgn > 0 else (ob[2 + k] + pp.min_gap_x - bb[k])
            if need > 1e-9:
                fixed, mover = (outer, inner) if idx == 0 else (inner, outer)
                for i in _side(m, mover, fixed, mine):
                    if k == 0:
                        m.atoms[i].x += sgn * need
                    else:
                        m.atoms[i].y += sgn * need
                rm = _repeat_marks(m, preset, atoms, crossing, spec, graft, axis)
        out.append((atoms, crossing, spec, graft, axis))
    return out


def _clear_link_branch(m: chem.Molecule, preset: Preset, pr: "BracketPair", branch: set[int], sign: int) -> bool:
    """A pair's lips kept clear of its chain's link branch (user 2026-12-18, MBAm): where the branch's ink (a
    label, a bond's line) comes within gap_below of a lip's stroke, the bracket's end on the link's side (the bottom
    on the first chain, sign 1; the top on the second, -1) stops gap_below short of that ink, the branch beyond it,
    as polymer_2_x1.0's DVB ring is; not past the pair's own ink (pr.own). Returns whether the lips are clear."""
    pp = preset.polymer
    hw = preset.lengths.line_width / 2
    g = pp.gap_below
    d = Drawer(m, preset)
    segs_: list[tuple[Point, Point]] = []
    for b in m.bonds:
        if b.a in branch and b.b in branch:
            geo = d.bond_geometry(b)
            segs_ += [(geo.frame.at(u0, v), geo.frame.at(u1, v)) for v, u0, u1 in geo.lines]
    boxes = [r.bbox() for i in branch if i in d.labels for r in d.labels[i].runs if r.bbox()]
    for _ in range(4):  # a shorter bracket has shorter lips: again until nothing meets them
        end = pr.bottom if sign > 0 else pr.top
        lip = pp.lip_per_height * (pr.bottom - pr.top)
        lips = [((pr.x[0], end), (pr.x[0] + lip, end)), ((pr.x[1] - lip, end), (pr.x[1], end))]
        reach = g + 2 * hw
        ys = [min(p[1], q[1]) if sign > 0 else max(p[1], q[1]) for p, q in segs_
              if any(segment_distance(a, b_, p, q) < reach for a, b_ in lips)]
        ys += [bx[1] if sign > 0 else bx[3] for bx in boxes if any(segment_box_dist(a, b_, bx) < reach for a, b_ in lips)]
        if not ys:
            return True
        new = min(ys) - reach - 0.01 if sign > 0 else max(ys) + reach + 0.01
        if (new - (pr.own[1] if sign > 0 else pr.own[0])) * sign < g:
            return False
        if sign > 0:
            pr.bottom = new
        else:
            pr.top = new
    return False


def _link_branch(m: chem.Molecule, seg: dict[int, int], link_atom: int | None) -> set[int]:
    """A crosslink's branch on one chain: the atoms off the unit's backbone on the way to the link atom (with
    whatever hangs on them); empty when the link atom is on the backbone (seg: the chain's atoms)."""
    if link_atom is None or seg.get(link_atom) is None:
        return set()
    path = _unit_path(m, seg, seg[link_atom])
    if link_atom in path:
        return set()
    prev, queue, stem = {link_atom: None}, [link_atom], None
    while queue and stem is None:
        u = queue.pop(0)
        for w, _ in m.neighbors(u):
            if w in seg and w not in prev:
                prev[w] = u
                if w in path:
                    stem = w
                    break
                queue.append(w)
    return _side(m, prev[stem], stem, set(seg)) if stem is not None else set()


def _finish_chain(m: chem.Molecule, p, preset: Preset, lengths: dict[frozenset[int], float], chain: int,
                  link_atom: int | None = None) -> "PolymerMarks":
    """finish() on one chain: its atoms only (a crosslink's other chain stays put). `link_atom`: the chain's end of a
    crosslink; the branch holding it (off the backbone) stays out of the brackets' heights (polymer_2_x1.0)."""
    pp = preset.polymer
    L = preset.lengths.bond_length
    seg = {a.idx: a.seg for a in m.atoms if a.chain == chain}
    n = len(p.units)

    def stretched(i: int, j: int) -> float:
        return lengths.get(frozenset((i, j)), pp.crossing_stretch) * L

    for pair in lengths:
        if not all(k in seg for k in pair) or len({seg[k] for k in pair}) < 2:
            continue
        i, j = sorted(pair, key=lambda k: seg[k])  # j in the next segment
        _stretch_level(m, seg, i, j, stretched(i, j))

    def junction(s: int) -> tuple[int, int]:
        for b in m.bonds:
            if {seg.get(b.a), seg.get(b.b)} == {s, s + 1}:
                return (b.a, b.b) if seg[b.a] == s else (b.b, b.a)
        raise ValueError(f"polymer: no bond joins segment {s} to {s + 1}")

    def along(i: int, j: int, dist: float) -> float:
        """x of the point dist from atom i toward atom j."""
        a, b = m.atoms[i].p, m.atoms[j].p
        return add(a, mul(unit(sub(b, a)), dist))[0]

    if p.kind != "block":
        groups = [list(range(1, n + 1))]
    else:  # a pair per bracketed unit; a bracket: false unit sits between two pairs
        groups = [[k] for k in range(1, n + 1) if p.units[k - 1].bracket]
    bracketed = {s for S in groups for s in S}
    labels = p.labels()
    if p.kind == "random":
        for k in range(1, n):
            _stretch_level(m, seg, *junction(k), stretched(*junction(k)))
        _unclash_pendants(m, seg, n, preset)
    reps = _place_repeats(m, preset, seg, p, chain, lengths)

    def ink(atoms: set[int], with_link: bool = True) -> tuple:
        """The atoms' ink and that of the repeats among them: brackets and subscripts (and the crosslink bond)."""
        boxes = [_ink(m, preset, atoms)]
        if with_link and link_atom is not None and link_atom in atoms:  # the crosslink bond, straight down (or up) one bond
            x, y = m.atoms[link_atom].p
            # padded so a bracket beside it keeps gap_x, its lip clear of the bond (min_gap_x is the bar's own floor)
            hw, dy = preset.lengths.line_width / 2 + pp.gap_x - pp.min_gap_x, (L if chain == 0 else -L)
            boxes.append((x - hw, min(y, y + dy), x + hw, max(y, y + dy)))
        for r_atoms, crossing, spec, graft, axis in reps:
            if set(r_atoms) <= atoms:
                rm = _repeat_marks(m, preset, r_atoms, crossing, spec, graft, axis)
                boxes += [bar_ink(*bar, rm.shape, preset) for bar in rm.bars]
                ln = richtext.layout_line(subscript_runs(rm.label), *rm.label_origin, pp.label_size, preset)
                boxes.append(ln.ink())
        return union_box(boxes)

    xs: list[tuple[float, float]] = []
    for g, S in enumerate(groups):
        lo, hi = S[0], S[-1]
        inside = {i for i, s in seg.items() if lo <= s <= hi}
        box = ink(inside)

        def mid_gap(i: int, j: int, own_len: bool) -> float:
            """Ink to a bracket at the midpoint of bond i (inside) - j, unstretched."""
            half = (length(sub(m.atoms[j].p, m.atoms[i].p)) if own_len else L) / 2
            x = along(i, j, half)
            return box[0] - x if x < box[0] else x - box[2]

        def beside_stretch(other: float) -> float:
            """A bracket beside a stretched bond: as far from the ink as the pair's other bracket at
            its bond's midpoint, within [min_gap_x, gap_x]; else gap_x."""
            return other if pp.min_gap_x <= other <= pp.gap_x else pp.gap_x

        left_mid = mid_gap(*junction(lo - 1)[::-1], lo - 1 not in bracketed)
        right_mid = mid_gap(*junction(hi), hi + 1 not in bracketed)
        # left bracket: on the bond from segment lo - 1
        outer, inner = junction(lo - 1)
        if lo - 1 not in bracketed:  # the start side or a bracketless segment
            run0 = abs(m.atoms[inner].x - m.atoms[outer].x)
            xl = along(inner, outer, length(sub(m.atoms[outer].p, m.atoms[inner].p)) / 2)
            if box[0] - xl < pp.min_gap_x:
                before = m.atoms[inner].x
                _stretch_level(m, seg, outer, inner, stretched(outer, inner))
                dx = m.atoms[inner].x - before
                xl = box[0] + dx - beside_stretch(right_mid)
                short = m.atoms[outer].x - (xl - run0 / 2)
                if short > 0:  # the bond must still reach half its old run past the bracket
                    _shift_from(m, seg, lo, short)
                    xl += short
            if lo - 1 > 0 or p.start:  # the drawn atoms outside keep min_gap_x from the bracket too
                ob = _ink(m, preset, {i for i, s in seg.items() if s == lo - 1})
                need = ob[2] + pp.min_gap_x - xl
                if need > 0:
                    _shift_from(m, seg, lo, need)
                    xl += need
        else:  # a block junction: this block's own place for '[', then the block moved block_gap from ']'
            own = along(inner, outer, L / 2)
            if box[0] - own < pp.min_gap_x:
                own = box[0] - beside_stretch(right_mid)
            gap = max(pp.block_gap, pp.label_dx + label_advance(labels[g - 1], preset) + pp.gap_x)
            dx = xs[-1][1] + gap - own
            _shift_from(m, seg, lo, dx)
            xl = own + dx
        # right bracket: on the bond to segment hi + 1
        inner, outer = junction(hi)
        box = ink(inside)
        run0 = abs(m.atoms[outer].x - m.atoms[inner].x)
        loose = hi + 1 not in bracketed  # the end side or a bracketless segment
        xr = along(inner, outer, (length(sub(m.atoms[outer].p, m.atoms[inner].p)) if loose else L) / 2)
        if xr - box[2] < pp.min_gap_x:
            xr = box[2] + beside_stretch(left_mid)
            if loose:
                _stretch_level(m, seg, inner, outer, stretched(inner, outer))
                short = (xr + run0 / 2) - m.atoms[outer].x
                if short > 0:
                    _shift_from(m, seg, hi + 1, short)
        if loose and (hi + 1 <= n or p.end):  # the drawn atoms outside keep min_gap_x from it
            ob = _ink(m, preset, {i for i, s in seg.items() if s == hi + 1})
            need = xr + pp.min_gap_x - ob[0]
            if need > 0:
                _shift_from(m, seg, hi + 1, need)
        xs.append((xl, xr))
    # heights: one span shared by the pairs (a pair holding a graft reaches past it as far as its graft needs)
    branch = _link_branch(m, seg, link_atom)
    spans = []
    pairs = []
    grafted = {i for r_atoms, _, _, graft, _ in reps if graft for i in r_atoms}
    for g, S in enumerate(groups):
        inside = {i for i, s in seg.items() if S[0] <= s <= S[-1]}
        box = ink(inside - branch - {w for i in inside & grafted for w, _ in m.neighbors(i)
                                     if m.atoms[w].end == "dangling"}, with_link=False)
        ys = [box[1], box[3]]
        crossing = []
        for (i, j), x in ((junction(S[0] - 1)[::-1], xs[g][0]), (junction(S[-1]), xs[g][1])):
            a, b = m.atoms[i].p, m.atoms[j].p  # i inside
            t = (x - a[0]) / (b[0] - a[0]) if abs(b[0] - a[0]) > 1e-9 else 0.5
            ys.append(a[1] + t * (b[1] - a[1]))
            crossing.append((_bond_idx(m, i, j), i))
        spans.append((min(ys), max(ys), bool(inside & grafted)))
        # a graft's free end is enclosed, as polymer_2_x1.0's y group (its atom 53; ChemDraw adds it on a re-save too:
        # gate phase 20); the backbone's ends are outside
        pairs.append(BracketPair(xs[g], 0.0, 0.0, labels[g], sorted(
            i for i in inside if m.atoms[i].end is None or any(w in grafted for w, _ in m.neighbors(i))), crossing))
    base = [sp for sp in spans if not sp[2]] or spans
    top, bottom = min(sp[0] for sp in base), max(sp[1] for sp in base)
    for g, (pr, sp) in enumerate(zip(pairs, spans)):
        pr.top = min(top, sp[0]) - pp.gap_above
        pr.bottom = max(bottom, sp[1]) + pp.gap_below
        # a graft's pair reaches down to its free end and stops FREE_END_CLEAR short, as polymer_2_x1.0's (213.50 to
        # the end's 213.57)
        free = [m.atoms[w].y for i in grafted if groups[g][0] <= seg[i] <= groups[g][-1]
                for w, _ in m.neighbors(i) if m.atoms[w].end == "dangling"]
        if sp[2] and free:
            pr.bottom = max(pr.bottom - pp.gap_below, min(free) - FREE_END_CLEAR)
        pr.full, pr.own = (pr.top, pr.bottom), (sp[0], sp[1])
        if branch & set(pr.atoms):
            _clear_link_branch(m, preset, pr, branch, 1 if chain == 0 else -1)
        pr.label_origin = (pr.x[1] + pp.label_dx, pr.bottom + pp.label_drop)
    marks = PolymerMarks(p.kind, pairs)
    for r_atoms, crossing, spec, graft, axis in reps:
        rm = _repeat_marks(m, preset, r_atoms, crossing, spec, graft, axis)
        if not graft:  # nested in the pair holding it (CDXML: a <bracketedgroup> inside the pair's)
            rm.nested_in = next(k for k, pr in enumerate(pairs) if set(r_atoms) <= set(pr.atoms))
        marks.repeats.append(rm)
    if p.kind == "random":
        for k in range(1, n):
            i, j = junction(k)
            a, b = m.atoms[i].p, m.atoms[j].p
            mid = mul(add(a, b), 0.5)
            u = unit(sub(b, a))
            # slash_angle clockwise from a rising bond (y down), as polymer_x1.0's; on a falling bond the mirror
            # image (polymer_2_x1.0's lower crosslinked chain: -60.5 from horizontal), never upright
            t = math.radians(pp.slash_angle if u[0] * u[1] <= 0 else -pp.slash_angle)
            d = (u[0] * math.cos(t) - u[1] * math.sin(t), u[0] * math.sin(t) + u[1] * math.cos(t))
            h = mul(d, pp.slash_length / 2)
            marks.slashes.append((_bond_idx(m, i, j), sub(mid, h), add(mid, h)))
        if p.ratio:
            ln = richtext.layout_line(str(p.ratio), 0.0, 0.0, preset.text.caption_size, preset)
            ink_ = ln.ink()
            cx = (pairs[0].x[0] + pairs[0].x[1]) / 2
            marks.ratio = str(p.ratio)
            marks.ratio_origin = (cx - (ink_[0] + ink_[2]) / 2, pairs[0].bottom + pp.ratio_drop)
    return marks


# --------------------------------------------------------------------------- per-bond lengths


def stretch_bond(m: chem.Molecule, i: int, j: int, factor: float, bond_length: float) -> None:
    """Bond i-j made factor x bond_length long along its own direction: the side with fewer
    atoms moves. A ring bond can't be stretched."""
    b = next((bd for bd in m.bonds if {bd.a, bd.b} == {i, j}), None)
    if b is None:
        raise ValueError(f"atoms {m.atoms[i].id} and {m.atoms[j].id} are not bonded")
    if b.ring:
        raise ValueError(f"bond {m.atoms[i].id}-{m.atoms[j].id} is in a ring; only acyclic bonds can be stretched")
    side_j = chem.molecule_side_of(m, j, i)
    side_i = chem.molecule_side_of(m, i, j)
    move, fixed, mover = (side_j, i, j) if len(side_j) <= len(side_i) else (side_i, j, i)
    d = sub(m.atoms[mover].p, m.atoms[fixed].p)
    delta = mul(unit(d), factor * bond_length - length(d))
    for k in move:
        m.atoms[k].x += delta[0]
        m.atoms[k].y += delta[1]
