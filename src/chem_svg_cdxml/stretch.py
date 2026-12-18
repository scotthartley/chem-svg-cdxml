"""Longer bonds in crowded structures (spec `long_bonds`; style-spec.md §25; backlog C14).

A bond between two labels whose visible line (its length less both labels' clips) is under
`long_bonds.below` x its length is crowded: Pd–PPh₃, Pd–Cl, Cu–NH₃, a haptic metal's Mn–CO leg.
ChemDraw's own organic bonds keep at least 0.19 (nitro N–O), so the bar sits under them.

A crowded bond's hub is its end with more bonds (both ends on a tie). Every bond off a hub is
stretched by the same factor, so a metal's ligands stay even:
- an acyclic bond grows along its own direction, the side away from the hub moving out with it;
- a ring bond scales its whole ring system (the ring and every ring sharing an atom with it) about
  the system's centroid, so the rings keep their shape; what hangs off the system moves with its
  attachment atom.
An η group on a coordination slot (coordination.py) counts as one of its metal's bonds: when the metal is
a hub, the ligand moves out along the η line so the line grows by the factor too (the user, 2026-12-18). The
η line runs from the metal to the C=C's midpoint (η²) or to the arc's apex, `haptic.arc_apex` bond lengths
short of the central atom (η³). A haptic metal's own layout (piano stool, sandwich) keeps §21's distances.
Templated rings are never scaled: a ring system with any atom of a chair (atoms with depth), a bridged
bicyclic cage, an η group or an atropisomer's perspective ring. Bonds a spec sets itself (bond_lengths, transition-state bonds)
keep their length.

Two labels on one atom's neighbours (a metal's donors) within long_bonds.label_gap bond lengths of each other
crowd it too (close_labels): their bonds to it count as crowded (cis-[CoCl2(en)2]+, the user, 2026-12-18).

The factor is 1 + k x long_bonds.step (1.25, 1.5), at most long_bonds.max. `auto` takes the smallest
that leaves no crowded bond, else the largest (validate.py's stub check reports what is left); a
number forces that factor on the hubs of every bond between two labels, crowded or not. Auto rotation runs first (species.stub_counter): a turn that clears the
crowding keeps the template, a stretch doesn't.
"""

from __future__ import annotations

import copy
import math

from . import chem
from .draw_mol import Drawer
from .graph import merge_overlapping, reach
from .preset import Preset


def crowded(mol: chem.Molecule, preset: Preset, d: Drawer | None = None, below: float | None = None
            ) -> list[chem.Bond]:
    """The bonds between two labels whose visible line is under `below` (default long_bonds.below) x
    their length; below=math.inf: every bond between two labels."""
    d = d or Drawer(mol, preset)
    below = preset.long_bonds.below if below is None else below
    out = []
    for b in mol.bonds:
        if b.a not in d.labels or b.b not in d.labels:
            continue
        length = math.dist(mol.atoms[b.a].p, mol.atoms[b.b].p)
        if length > 0 and length - d.end_clip(b, b.a) - d.end_clip(b, b.b) < below * length:
            out.append(b)
    return out


def _box_gap(a, b) -> float:
    """The gap between boxes a and b (x0, y0, x1, y1); negative: how deep they overlap."""
    dx, dy = max(a[0] - b[2], b[0] - a[2], 0.0), max(a[1] - b[3], b[1] - a[3], 0.0)
    if dx or dy:
        return math.hypot(dx, dy)
    return -min(a[2] - b[0], b[2] - a[0], a[3] - b[1], b[3] - a[1])


def close_labels(mol: chem.Molecule, preset: Preset, d: Drawer | None = None) -> list[chem.Bond]:
    """The bonds from a shared neighbour (a metal) to two of its labeled neighbours whose labels come within
    long_bonds.label_gap bond lengths of each other (cis-[CoCl2(en)2]+'s NH2 labels at 1.25): crowded too."""
    d = d or Drawer(mol, preset)
    limit = preset.long_bonds.label_gap * preset.lengths.bond_length
    boxes = {i: [b for b in (r.bbox() for r in lab.runs) if b] for i, lab in d.labels.items()}
    out: dict[int, chem.Bond] = {}
    for h in d.labels:
        near = [(w, b) for w, b in mol.neighbors(h) if boxes.get(w)]
        for k, (i, bi) in enumerate(near):
            for j, bj in near[k + 1:]:
                if min(_box_gap(x, y) for x in boxes[i] for y in boxes[j]) < limit:
                    out[bi.idx], out[bj.idx] = bi, bj
    return list(out.values())


def factors(preset: Preset) -> list[float]:
    """The stretch factors in order: 1 + step, 1 + 2 step, ... up to max."""
    lb = preset.long_bonds
    out, k = [], 1
    while 1.0 + k * lb.step <= lb.max + 1e-9:
        out.append(round(1.0 + k * lb.step, 6))
        k += 1
    return out


def _adjacency(mol: chem.Molecule) -> dict[int, set[int]]:
    """Each atom's neighbours: its bonds, plus a haptic metal's link to its η group's atoms."""
    adj: dict[int, set[int]] = {a.idx: set() for a in mol.atoms}
    for b in mol.bonds:
        adj[b.a].add(b.b)
        adj[b.b].add(b.a)
    for g in mol.haptic:
        for i in g.atoms:
            adj[g.metal].add(i)
            adj[i].add(g.metal)
    return adj


def ring_bonds(mol: chem.Molecule) -> set[int]:
    """Bonds on a cycle of the drawn bonds (their ends still joined without them), a ring through a
    metal included (a chelate: Bond.ring and Molecule.rings may leave its dative bonds out)."""
    out = set()
    for b in mol.bonds:
        adj: dict[int, set[int]] = {}
        for o in mol.bonds:
            if o.idx != b.idx:
                adj.setdefault(o.a, set()).add(o.b)
                adj.setdefault(o.b, set()).add(o.a)
        if b.b in reach(b.a, lambda u: adj.get(u, ())):
            out.add(b.idx)
    return out


def ring_systems(mol: chem.Molecule, rings: set[int]) -> list[set[int]]:
    """The ring systems: the atoms of ring bonds `rings`, merged while they share an atom (fused, spiro
    and bridged rings are one system)."""
    return merge_overlapping({b.a, b.b} for b in mol.bonds if b.idx in rings)


def _templated(mol: chem.Molecule, rings: set[int]) -> set[int]:
    """Atoms of rings drawn on a template: chairs (atoms with depth), a bicyclic cage, η groups,
    perspective rings."""
    out = {a.idx for a in mol.atoms if a.z}
    for g in mol.haptic:
        out |= set(g.atoms)
    for r in mol.persp_rings:
        out |= set(r)
    if mol.cage is not None:
        for s in ring_systems(mol, rings):
            out |= s
    return out


def _side(adj: dict[int, set[int]], start: int, block: set[int]) -> set[int]:
    """Atoms reached from `start` without entering `block`."""
    return reach(start, adj.__getitem__, lambda u, w: w not in block)


def hubs(mol: chem.Molecule, bonds: list[chem.Bond]) -> set[int]:
    """Each bond's end with more bonds, both ends on a tie."""
    out = set()
    for b in bonds:
        da, db = mol.degree(b.a), mol.degree(b.b)
        out |= {b.a} if da > db else {b.b} if db > da else {b.a, b.b}
    return out


def stretch(mol: chem.Molecule, bonds: list[chem.Bond], factor: float, keep: set[int] = frozenset(),
            preset: Preset | None = None) -> chem.Molecule:
    """A copy of mol with every bond off the hubs of `bonds` `factor` x longer (module docstring).
    `keep`: bond indices whose length is the spec's own. `preset`: for an η³ arc's apex (an η group on a slot)."""
    m = copy.deepcopy(mol)
    adj = _adjacency(m)
    ring_bond = ring_bonds(m)
    templated = _templated(m, ring_bond)
    hub = hubs(m, bonds)
    systems = [s for s in ring_systems(m, ring_bond) if not s & templated]
    scaled = [s for s in systems
              if any(b.idx in ring_bond and b.idx not in keep and b.a in s and b.b in s and (b.a in hub or b.b in hub)
                     for b in m.bonds)]
    for s in scaled:
        cx = sum(m.atoms[i].x for i in s) / len(s)
        cy = sum(m.atoms[i].y for i in s) / len(s)
        moves = {}
        for r in s:
            nx, ny = cx + factor * (m.atoms[r].x - cx), cy + factor * (m.atoms[r].y - cy)
            dx, dy = nx - m.atoms[r].x, ny - m.atoms[r].y
            moves[r] = (dx, dy)
            for w in adj[r] - s:  # what hangs off r, carried with it
                for k in _side(adj, w, s):
                    moves[k] = (dx, dy)
        for k, (dx, dy) in moves.items():
            m.atoms[k].x += dx
            m.atoms[k].y += dy
    done = set()
    for b in m.bonds:
        if b.idx in done or b.idx in ring_bond or b.idx in keep or b.ts or b.persp or not (b.a in hub or b.b in hub):
            continue
        done.add(b.idx)
        h, n = (b.a, b.b) if b.a in hub else (b.b, b.a)
        side_n, side_h = _side(adj, n, {h}), _side(adj, h, {n})
        if h in side_n:  # joined round another way (a haptic link): a ring in effect
            continue
        move, sign = (side_n, 1.0) if len(side_n) <= len(side_h) else (side_h, -1.0)
        ux, uy = m.atoms[n].x - m.atoms[h].x, m.atoms[n].y - m.atoms[h].y
        grow = (factor - 1.0) * sign
        for k in move:
            m.atoms[k].x += ux * grow
            m.atoms[k].y += uy * grow
    for g in m.haptic:
        if g.slot and g.metal in hub:
            _move_eta(m, adj, g, factor, preset)
    return m


def _move_eta(m: chem.Molecule, adj, g, factor: float, preset: Preset | None) -> None:
    """Move a slotted η group's ligand out along its η line so the line is `factor` x as long (module docstring)."""
    P = m.atoms[g.metal].p
    ats = [m.atoms[i].p for i in g.atoms]
    if g.kind == "eta2":  # the line ends at the C=C's midpoint
        end = ((ats[0][0] + ats[1][0]) / 2, (ats[0][1] + ats[1][1]) / 2)
        line = math.dist(P, end)
    else:  # η³: at the arc's apex, arc_apex bond lengths short of the central atom
        if preset is None:
            raise ValueError("stretching an η³ group on a slot needs the preset (haptic.arc_apex)")
        end = ats[1]
        line = math.dist(P, end) - preset.haptic.arc_apex * preset.lengths.bond_length
    d = math.dist(P, end)
    ux, uy = (end[0] - P[0]) / d, (end[1] - P[1]) / d
    grow = (factor - 1.0) * line
    for k in _side(adj, g.atoms[0], {g.metal}):
        m.atoms[k].x += ux * grow
        m.atoms[k].y += uy * grow


def long_bonds(mol: chem.Molecule, preset: Preset, mode: str | float, keep: set[int] = frozenset()
               ) -> chem.Molecule:
    """mol with its crowded bonds stretched (module docstring): `mode` auto, off or a factor."""
    if mode == "off":
        return mol
    if mode != "auto":  # forced: every bond between two labels, crowded or not
        forced = crowded(mol, preset, below=math.inf)
        return stretch(mol, forced, float(mode), keep, preset) if forced else mol
    first = {b.idx: b for b in crowded(mol, preset) + close_labels(mol, preset)}
    if not first:
        return mol
    out = mol
    for f in factors(preset):
        out = stretch(mol, list(first.values()), f, keep, preset)
        if not crowded(out, preset) and not close_labels(out, preset):
            break
    return out
