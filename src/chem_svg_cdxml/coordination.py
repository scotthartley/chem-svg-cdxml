"""Coordination geometry (style-spec.md §22; coord_geom_x1.0).

A spec's `coordination: [{metal, shape, ligands}]` puts each donor atom of a metal on a fixed direction,
the shape's slots in order (SLOTS: degrees counter-clockwise on screen from +x, and the bond's mark).
Every ligand of the metal is listed: the metal's other bonds would have no place.

Layout (in chem's layout units, STANDARD_BOND per bond): the metal at the origin; each ligand laid out
alone by CoordGen and carried rigidly onto its slot.
- A monodentate ligand is laid out with the metal as its substituent (its own bond directions kept) and
  turned so the metal–donor bond lies on its slot, a bond length long (a crowded one is stretched later, as any
  crowded bond: stretch.py). It may
  be mirrored about the slot: of the 2^n choices the one crowding the other ligands least (chem's
  cross_crowding, as 1.0's square-planar cross), ties unmirrored.
- A chelate (two donors on one ligand, on two cis slots) is laid out with its ring closed through
  max(1, 6 - b) dummy atoms in place of the metal (b: the atoms of the shortest donor-to-donor path), so a
  five-membered chelate's backbone is a hexagon's three edges, as bpy and dppe in coord_geom_x1.0. The
  ligand is carried rigidly so the donors land on their slots at r = d / (2 sin(θ / 2)) from the metal
  (d: the donors' distance, θ: the slots' angle): bpy over two octahedral slots 60° apart is Ru–N 2.0
  bond lengths (Ru(bpy)3, exact). The mirror side is the one with the dummies nearer the metal (the
  backbone away from it).
- A flexible chelate (no bond of its donor-to-donor path in a ring of the ligand: en, dppe, acac) on a wedged
  shape (not FLAT) is not carried rigidly (the user, 2026-12-18, M5 r6): its donors go on their slots a bond length
  out, as a monodentate's, and its backbone is fitted between them as an arc of bond-length chords away from the
  metal (_flex_chelate). The rigid rule gave an en over a 60° pair 2.0 and one over 120° 1.155 in one complex.
- A square-planar metal with one chelate and two other ligands is drawn as coord_geom_x1.0's (dppe)PdCl2:
  the chelate's donors SQUARE_BITE apart, the others SQUARE_OTHERS apart, opposite (_square_chelate).
- Three or more donors on one ligand, and a ligand on two metals, are refused.
- An η² / η³ group (haptic.py) takes one slot, named in `ligands` by any of its bound atoms (C17; the user,
  2026-12-18): its η line runs along the slot, the ligand at haptic's measured distance (η²: the C=C's midpoint
  `haptic.eta2_distance` bond lengths out, the C=C square to the slot; η³: the arc's apex a bond length out), placed
  as haptic places it on its stand-in's direction (substituents away from the metal), the mirror choices left to
  the crowding pick. On a wedge or hash slot the η line is drawn plain. η⁵ / η⁶ rings take no slot (spec.py).

The drawing is not turned by default (the slots are the drawing); `orientation.rotate` turns it. A flip
mirrors it and swaps every wedge and hash, which keeps the molecule (a mirror in the page and one through
it: a C2 turn), Δ stays Δ.
"""

from __future__ import annotations

import itertools
import math
import statistics

from rdkit import Chem
from rdkit.Chem import rdDepictor

from .chem import COORD_SHAPE, HAPTIC_METAL, idx_by_map, reached_without
from .geometry import Point, add, dot, mul, perp, rotate, screen_dir, sub, unit
from .haptic import HAPTIC_GROUP, HAPTIC_STEREO, rigid

LIGANDS = "_coordLigands"  # metal atom: its donors' map numbers in slot order, "5,4,3" (an abbreviation keeps maps, not props)
STANDARD_BOND = 1.5  # chem.STANDARD_BOND (layout units)
CHELATE_RING = 6  # a chelate is laid out with its ring closed to this many atoms (bpy, dppe: a hexagon's edges)

# coord_geom_x1.0 (style-spec.md §22): (direction, mark) per slot, in the spec's slot order. Linear is unmeasured
# (a straight line). Every wedge and hash narrow at the metal.
SLOTS = {
    "linear": ((180.0, None), (0.0, None)),
    "T": ((180.0, None), (0.0, None), (90.0, None)),
    "square_planar": ((180.0, None), (90.0, None), (0.0, None), (270.0, None)),
    "tetrahedral": ((90.0, None), (210.0, None), (285.0, "wedge"), (345.0, "hash")),
    "trigonal_bipyramidal": ((90.0, None), (270.0, None), (180.0, None), (330.0, "wedge"), (30.0, "hash")),
    "octahedral": ((90.0, None), (270.0, None), (210.0, "wedge"), (330.0, "wedge"), (30.0, "hash"), (150.0, "hash")),
}
SLOT_NAMES = {
    "linear": ("left", "right"),
    "T": ("left", "right", "up"),
    "square_planar": ("left", "up", "right", "down"),
    "tetrahedral": ("up", "left", "front (wedge)", "back (hash)"),
    "trigonal_bipyramidal": ("up", "down", "left", "front (wedge)", "back (hash)"),
    "octahedral": ("up", "down", "front left (wedge)", "front right (wedge)", "back right (hash)", "back left (hash)"),
}
FLAT = frozenset({"linear", "T", "square_planar"})
# A square-planar chelate complex (coord_geom_x1.0's (dppe)PdCl2, hand-placed: bite 98.4°, the Cl 60.0° apart).
# Round defaults (the user, 2026-12-14): an exact square leaves the Cl stubs once turned.
SQUARE_BITE = 100.0
SQUARE_OTHERS = 60.0


def mark(mol: Chem.Mol, groups) -> None:
    """Check the spec's coordination groups (spec.Coordination) on the parsed mol and set COORD_SHAPE and
    LIGANDS on each metal."""
    from .chem import is_metal
    by_map = idx_by_map(mol)
    for g in groups:
        where = f"coordination ({g.shape}, metal {g.metal})"
        for m in [g.metal, *g.ligands]:
            if m not in by_map:
                raise ValueError(f"{where}: no atom has map number {m}")
        mi = by_map[g.metal]
        ma = mol.GetAtomWithIdx(mi)
        if not is_metal(ma.GetAtomicNum()):
            raise ValueError(f"{where}: atom {g.metal} ({ma.GetSymbol()}) is not a metal")
        nbs = {n.GetIdx() for n in ma.GetNeighbors()}
        donors = [by_map[m] for m in g.ligands]
        eta = _eta_atoms(mol, mi)
        loose = [m for m, i in zip(g.ligands, donors) if i not in nbs and i not in eta]
        if loose:
            raise ValueError(f"{where}: atom {loose[0]} is not bonded to the metal")
        extra = sorted(nbs - set(donors))
        n_bonds = len(nbs) + len({mol.GetAtomWithIdx(i).GetIntProp(HAPTIC_GROUP) for i in eta})
        if extra:
            a = mol.GetAtomWithIdx(extra[0])
            what = f"atom {a.GetAtomMapNum()}" if a.GetAtomMapNum() else f"an unmapped {a.GetSymbol()}"
            raise ValueError(f"{where}: the metal is also bonded to {what}; list every ligand ({n_bonds} bonds, "
                             f"{g.shape} has {len(SLOTS[g.shape])} slots)")
        ma.SetProp(COORD_SHAPE, g.shape)
        ma.SetProp(LIGANDS, ",".join(str(m) for m in g.ligands))


def _eta_atoms(mol: Chem.Mol, metal: int) -> set[int]:
    """The atoms of the η groups (haptic.py) bound to `metal`."""
    a = mol.GetAtomWithIdx(metal)
    if not a.HasProp(HAPTIC_METAL):
        return set()
    gs = {int(g) for g in a.GetProp(HAPTIC_METAL).split(",")}
    return {b.GetIdx() for b in mol.GetAtoms() if b.HasProp(HAPTIC_GROUP) and b.GetIntProp(HAPTIC_GROUP) in gs}


def _eta_group(mol: Chem.Mol, atom: int) -> list[int]:
    """An η group's bound atoms in order (haptic.py's HAPTIC_ORDER), from any one of them."""
    from .haptic import HAPTIC_ORDER
    g = mol.GetAtomWithIdx(atom).GetIntProp(HAPTIC_GROUP)
    got = [(b.GetIntProp(HAPTIC_ORDER), b.GetIdx()) for b in mol.GetAtoms()
           if b.HasProp(HAPTIC_GROUP) and b.GetIntProp(HAPTIC_GROUP) == g]
    return [i for _, i in sorted(got)]


def groups_of(mol: Chem.Mol) -> list[tuple[int, str, list[int]]]:
    """(metal, shape, donors in slot order) per coordination metal of a marked mol."""
    by_map = idx_by_map(mol)
    out = []
    for a in mol.GetAtoms():
        if not a.HasProp(COORD_SHAPE):
            continue
        shape = a.GetProp(COORD_SHAPE)
        maps = [int(m) for m in a.GetProp(LIGANDS).split(",")]
        lost = [m for m in maps if m not in by_map]
        if lost:
            raise ValueError(f"coordination ({shape}): ligand {lost[0]} is gone after abbreviations")
        out.append((a.GetIdx(), shape, [by_map[m] for m in maps]))
    return out


def _sub_layout(mol: Chem.Mol, keep: list[int], extra_chain: tuple[int, int, int] | None = None
                ) -> tuple[dict[int, Point], list[Point]]:
    """CoordGen layout of the atoms `keep` of mol (its dative bonds as single), scaled to STANDARD_BOND
    per real bond. `extra_chain` (a, b, k): k dummy atoms joining a to b. Returns ({atom: point} for the
    kept atoms, the dummies' points)."""
    from .chem import coords, dative_as_single, prefer_coordgen
    m = Chem.RWMol(dative_as_single(Chem.Mol(mol)))
    keep_set = set(keep)
    for j in sorted(set(range(m.GetNumAtoms())) - keep_set, reverse=True):
        m.RemoveAtom(j)
    new_of = {old: new for new, old in enumerate(sorted(keep_set))}
    dummies = []
    if extra_chain is not None:
        a, b, k = extra_chain
        prev = new_of[a]
        for _ in range(k):
            d = m.AddAtom(Chem.Atom(0))
            m.AddBond(prev, d, Chem.BondType.SINGLE)
            dummies.append(d)
            prev = d
        m.AddBond(prev, new_of[b], Chem.BondType.SINGLE)
    sub_mol = m.GetMol()
    sub_mol.UpdatePropertyCache(strict=False)
    with prefer_coordgen(True):
        rdDepictor.Compute2DCoords(sub_mol)
    pts = coords(sub_mol)
    real = [math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in sub_mol.GetBonds()
            if b.GetBeginAtomIdx() not in dummies and b.GetEndAtomIdx() not in dummies]
    k_len = STANDARD_BOND / statistics.median(real) if real else 1.0
    pts = [mul(p, k_len) for p in pts]
    return {old: pts[new] for old, new in new_of.items()}, [pts[d] for d in dummies]


def _units(mol: Chem.Mol, metal: int, donors: list[int]) -> list[tuple[set[int], list[int]]]:
    """The metal's ligands: (atoms, slot indices of its donors) each, in slot order of the first donor."""
    out: list[tuple[set[int], list[int]]] = []
    for k, d in enumerate(donors):
        if any(d in atoms for atoms, _ in out):
            continue
        atoms = _without_metal(mol, d, metal)
        slots = [j for j, e in enumerate(donors) if e in atoms]
        others = [a for a in atoms if mol.GetAtomWithIdx(a).HasProp(COORD_SHAPE)]
        if others:
            raise ValueError("coordination: a ligand bound to two metals is not drawn yet")
        if len(slots) > 2:
            raise ValueError(f"coordination: a ligand with {len(slots)} donor atoms (tridentate or more) is not "
                             "drawn yet; two donors (a chelate) at most")
        out.append((atoms, slots))
    return out


def _without_metal(mol: Chem.Mol, start: int, metal: int) -> set[int]:
    """Atoms reached from start without entering the metal (a chelate's ring passes through it)."""
    return reached_without(mol, start, metal)


def _mono(mol: Chem.Mol, metal: int, donor: int, atoms: set[int], ang: float, length: float
          ) -> list[dict[int, Point]]:
    """A monodentate ligand on its slot: as laid out, and mirrored about the slot."""
    pts, _ = _sub_layout(mol, sorted(atoms | {metal}))
    u = screen_dir(ang)
    D = mul(u, length)
    out = []
    for mirror in (False, True):
        new = rigid([pts[i] for i in sorted(atoms)], pts[donor], pts[metal], D, (0.0, 0.0), mirror)
        out.append(dict(zip(sorted(atoms), new)))
    return out


def _eta(mol: Chem.Mol, bound: list[int], atoms: set[int], ang: float, hp) -> list[dict[int, Point]]:
    """An η² / η³ ligand on its slot (module docstring), as haptic.layout places one on its stand-in's
    direction: the choices with its substituents farthest from the metal, unmirrored first."""
    pts, _ = _sub_layout(mol, sorted(atoms))
    L = STANDARD_BOND
    d = screen_dir(ang)
    lig = sorted(atoms)
    if len(bound) == 3:  # η³: the central atom on the slot, the termini toward the metal
        a, c, e = bound
        Bp = mul(d, (1.0 + hp.arc_apex) * L)
        mid_ae = mul(add(pts[a], pts[e]), 0.5)
        return [dict(zip(lig, rigid([pts[i] for i in lig], pts[c], mid_ae, Bp, (0.0, 0.0), mirror)))
                for mirror in (False, True)]
    a, b = bound
    M = mul(d, hp.eta2_distance * L)
    mid = mul(add(pts[a], pts[b]), 0.5)
    others = [i for i in lig if i not in bound]
    cands = []
    for mirror in (False, True):
        for sgn in (1, -1):
            pos = dict(zip(lig, rigid([pts[i] for i in lig], mid, pts[b], M, add(M, mul(perp(d), sgn)), mirror)))
            away = round(sum(dot(sub(pos[i], M), d) for i in others), 6)
            cands.append((away, pos))
    top = max(w for w, _ in cands)
    return [pos for w, pos in cands if w == top]


def _chelate(mol: Chem.Mol, metal: int, d1: int, d2: int, atoms: set[int], a1: float, a2: float
             ) -> dict[int, Point]:
    """A chelate's two donors on their slots (module docstring)."""
    theta = abs((a2 - a1 + 180.0) % 360.0 - 180.0)
    if theta > 179.0:
        raise ValueError("coordination: a chelate's two donors are on trans slots; give them cis slots")
    sub_mol = Chem.RWMol(mol)
    sub_mol.RemoveBond(metal, d1)
    sub_mol.RemoveBond(metal, d2)
    b = len(Chem.GetShortestPath(sub_mol, d1, d2))
    pts, dummies = _sub_layout(mol, sorted(atoms), (d1, d2, max(1, CHELATE_RING - b)))
    d = math.dist(pts[d1], pts[d2])
    r = d / (2.0 * math.sin(math.radians(theta) / 2.0))
    t1, t2 = mul(screen_dir(a1), r), mul(screen_dir(a2), r)
    best = None
    for mirror in (False, True):
        moved = rigid([pts[i] for i in sorted(atoms)] + dummies, pts[d1], pts[d2], t1, t2, mirror)
        near = sum(math.hypot(*p) for p in moved[len(atoms):])
        if best is None or near < best[0] - 1e-9:
            best = (near, dict(zip(sorted(atoms), moved[:len(atoms)])))
    return best[1]


def _flexible(mol: Chem.Mol, metal: int, d1: int, d2: int) -> list[int] | None:
    """A flexible chelate's donor-to-donor path (en, dppe, acac: no bond of it in a ring of the ligand), d1 first;
    None for a rigid one (bpy, phen: the path's middle bond joins two rings, its other bonds are in them)."""
    m = Chem.RWMol(mol)
    m.RemoveBond(metal, d1)
    m.RemoveBond(metal, d2)
    m.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(m)
    path = list(Chem.GetShortestPath(m, d1, d2))
    ring = m.GetRingInfo()
    if any(ring.NumBondRings(m.GetBondBetweenAtoms(a, b).GetIdx()) for a, b in zip(path, path[1:])):
        return None
    return path


def _arc(t1: Point, t2: Point, k: int, L: float) -> list[Point]:
    """k + 1 points from t1 to t2, k chords of length L on a circle through both, bulging away from the
    origin (the metal): a flexible chelate's backbone."""
    D = math.dist(t1, t2)
    m = mul(add(t1, t2), 0.5)
    n = unit(m) if math.hypot(*m) > 1e-9 else perp(unit(sub(t2, t1)))
    if D >= k * L - 1e-9:  # too far apart to bow: a straight line
        return [add(t1, mul(sub(t2, t1), j / k)) for j in range(k + 1)]
    lo, hi = 1e-9, 2.0 * math.pi - 1e-9  # the arc's angle: its chord L sin(phi/2) / sin(phi/2k) falls from kL to 0
    for _ in range(100):
        phi = 0.5 * (lo + hi)
        if L * math.sin(phi / 2.0) / math.sin(phi / (2.0 * k)) > D:
            lo = phi
        else:
            hi = phi
    R = L / (2.0 * math.sin(phi / (2.0 * k)))
    c = sub(m, mul(n, R * math.cos(phi / 2.0)))
    th = math.atan2(t1[1] - c[1], t1[0] - c[0])
    s = max((1.0, -1.0), key=lambda s: dot(sub((c[0] + R * math.cos(th + s * phi / 2.0),
                                                 c[1] + R * math.sin(th + s * phi / 2.0)), m), n))
    return [(c[0] + R * math.cos(th + s * j * phi / k), c[1] + R * math.sin(th + s * j * phi / k))
            for j in range(k + 1)]


def _flex_chelate(mol: Chem.Mol, metal: int, path: list[int], atoms: set[int], a1: float, a2: float,
                  length: float) -> dict[int, Point]:
    """A flexible chelate (module docstring): its donors on their slots `length` from the metal, as a monodentate
    ligand's, its backbone an arc of bond-length chords between them away from the metal; what hangs off a path
    atom (dppe's phenyls) is carried with it, turned with the ring's outward bisector there."""
    d1, d2 = path[0], path[-1]
    theta = abs((a2 - a1 + 180.0) % 360.0 - 180.0)
    if theta > 179.0:
        raise ValueError("coordination: a chelate's two donors are on trans slots; give them cis slots")
    pts, dummies = _sub_layout(mol, sorted(atoms), (d1, d2, max(1, CHELATE_RING - len(path))))
    new = dict(zip(path, _arc(mul(screen_dir(a1), length), mul(screen_dir(a2), length), len(path) - 1,
                              STANDARD_BOND)))
    old_ring = [pts[i] for i in path] + dummies[::-1]  # the dummies run d1 -> d2
    new_ring = [new[i] for i in path] + [(0.0, 0.0)]

    def area(ring):
        return sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(ring, ring[1:] + ring[:1]))
    if (area(old_ring) > 0) != (area(new_ring) > 0):  # the other hand: mirror the layout first
        pts = {i: (-x, y) for i, (x, y) in pts.items()}
        dummies = [(-x, y) for x, y in dummies]
        old_ring = [pts[i] for i in path] + dummies[::-1]

    def outward(p: Point, a: Point, b: Point) -> float:  # the outward bisector's angle at p, between a and b
        w = add(unit(sub(a, p)), unit(sub(b, p)))
        w = mul(w, -1) if math.hypot(*w) > 1e-9 else perp(unit(sub(b, a)))
        return math.atan2(w[1], w[0])
    n = len(path)
    on_path = set(path)
    for j, i in enumerate(path):
        o = outward(old_ring[j], old_ring[j - 1], old_ring[(j + 1) % len(old_ring)])
        w = outward(new_ring[j], new_ring[j - 1], new_ring[(j + 1) % (n + 1)])
        cs, sn = math.cos(w - o), math.sin(w - o)
        seen, queue = {i}, [i]
        while queue:  # the branch hanging off i, carried with it
            for nb in mol.GetAtomWithIdx(queue.pop()).GetNeighbors():
                k = nb.GetIdx()
                if k in atoms and k not in on_path and k not in seen:
                    seen.add(k)
                    queue.append(k)
                    dx, dy = sub(pts[k], pts[i])
                    new[k] = add(new[i], (dx * cs - dy * sn, dx * sn + dy * cs))
    return new


def _square_chelate(shape: str, units) -> list[float] | None:
    """A square-planar metal with one chelate and two other ligands, drawn as (dppe)PdCl2 in coord_geom_x1.0
    (the user, 2026-12-14): the other two SQUARE_OTHERS apart, the chelate's donors SQUARE_BITE apart, both
    pairs centered on the line through the chelate's slots' bisector. None for anything else (the slots)."""
    if shape != "square_planar":
        return None
    chel = [ks for _, ks in units if len(ks) == 2]
    if len(chel) != 1:
        return None
    k1, k2 = chel[0]
    a1, a2 = SLOTS[shape][k1][0], SLOTS[shape][k2][0]
    turn = (a2 - a1 + 180.0) % 360.0 - 180.0  # ±90: a2 from a1
    if abs(turn) > 179.0:
        return None  # trans: _chelate refuses it
    mid = a1 + turn / 2.0
    out = [a for a, _ in SLOTS[shape]]
    out[k1], out[k2] = mid - math.copysign(SQUARE_BITE / 2.0, turn), mid + math.copysign(SQUARE_BITE / 2.0, turn)
    for k in range(4):
        if k not in (k1, k2):  # 45° off the opposite direction: pulled to SQUARE_OTHERS / 2 off it
            off = (out[k] - (mid + 180.0) + 180.0) % 360.0 - 180.0
            out[k] = mid + 180.0 + math.copysign(SQUARE_OTHERS / 2.0, off)
    return out


def layout(mol: Chem.Mol, rotate_deg, flip_h: bool, flip_v: bool, chicken_foot: bool = True, preset_haptic=None
           ) -> None:
    """Lay out a species with coordination metals in place (chem layout units; module docstring).
    preset_haptic: the preset's haptic values, for a metal with an η group."""
    from . import chem
    from .chem import cross_crowding
    L = STANDARD_BOND
    chem.layout_2d(mol, chicken_foot)  # everything not round a coordination metal, and where each fragment is
    pts = chem.coords(mol)
    for metal, shape, donors in groups_of(mol):
        length = L
        slots = SLOTS[shape]
        choices: list[list[dict[int, Point]]] = []
        units = _units(mol, metal, donors)
        angles = _square_chelate(shape, units) or [a for a, _ in slots]
        eta = _eta_atoms(mol, metal)
        for atoms, ks in units:
            if donors[ks[0]] in eta:
                if preset_haptic is None:
                    raise ValueError("an η group on a coordination metal needs the preset's haptic values")
                choices.append(_eta(mol, _eta_group(mol, donors[ks[0]]), atoms, angles[ks[0]], preset_haptic))
            elif len(ks) == 1:
                choices.append(_mono(mol, metal, donors[ks[0]], atoms, angles[ks[0]], length))
            else:
                path = None if shape in FLAT else _flexible(mol, metal, donors[ks[0]], donors[ks[1]])
                if path is not None:
                    choices.append([_flex_chelate(mol, metal, path, atoms, angles[ks[0]], angles[ks[1]], length)])
                else:
                    choices.append([_chelate(mol, metal, donors[ks[0]], donors[ks[1]], atoms,
                                             angles[ks[0]], angles[ks[1]])])
        best = min(itertools.product(*[range(len(c)) for c in choices]),
                   key=lambda pick: (round(cross_crowding([c[p] for c, p in zip(choices, pick)], L), 6), sum(pick)))
        P = pts[metal]
        for c, p in zip(choices, best):
            for i, q in c[p].items():
                pts[i] = add(P, q)
        for k, d in enumerate(donors):
            kind = slots[k][1]
            if kind and d not in eta:  # an η line on a wedge or hash slot: plain (the user, 2026-12-18)
                mol.GetBondBetweenAtoms(metal, d).SetProp(HAPTIC_STEREO, f"{kind}:{metal}")
    pts = _separate(mol, pts)
    if rotate_deg not in (None, "auto") and float(rotate_deg) % 360:
        pts = [rotate(p, float(rotate_deg)) for p in pts]
    if flip_h:
        pts = [(-x, y) for x, y in pts]
    if flip_v:
        pts = [(x, -y) for x, y in pts]
    if flip_h != flip_v:  # one mirror in the page: swap wedges and hashes to keep the molecule
        for bd in mol.GetBonds():
            if bd.HasProp(HAPTIC_STEREO):
                kind, narrow = bd.GetProp(HAPTIC_STEREO).split(":")
                bd.SetProp(HAPTIC_STEREO, f"{'hash' if kind == 'wedge' else 'wedge'}:{narrow}")
    chem.set_coords(mol, pts)


def _joined_frags(mol: Chem.Mol) -> list[list[int]]:
    """The mol's fragments, an η ligand's joined to its metal's (the η bond is drawn, not stored)."""
    frags = [set(f) for f in Chem.GetMolFrags(mol)]
    of = {i: k for k, f in enumerate(frags) for i in f}
    parent = list(range(len(frags)))

    def root(k):
        while parent[k] != k:
            k = parent[k]
        return k

    for a in mol.GetAtoms():
        if a.HasProp(HAPTIC_METAL):
            for i in _eta_atoms(mol, a.GetIdx()):
                parent[root(of[i])] = root(of[a.GetIdx()])
    out: dict[int, list[int]] = {}
    for k, f in enumerate(frags):
        out.setdefault(root(k), []).extend(f)
    return [sorted(f) for f in out.values()]


def _separate(mol: Chem.Mol, pts: list[Point]) -> list[Point]:
    """Fragments side by side, left to right as laid out, a bond length between their boxes, when a
    rebuilt complex overlaps another fragment (a counterion)."""
    frags = _joined_frags(mol)
    if len(frags) < 2:
        return pts

    def box(f):
        xs, ys = [pts[i][0] for i in f], [pts[i][1] for i in f]
        return min(xs), min(ys), max(xs), max(ys)

    boxes = [box(f) for f in frags]
    gap = STANDARD_BOND
    if not any(a[0] < b[2] + gap and b[0] < a[2] + gap and a[1] < b[3] + gap and b[1] < a[3] + gap
               for a, b in itertools.combinations(boxes, 2)):
        return pts
    order = sorted(range(len(frags)), key=lambda k: (boxes[k][0] + boxes[k][2]) / 2)
    out = list(pts)
    x = boxes[order[0]][2]
    cy = (boxes[order[0]][1] + boxes[order[0]][3]) / 2
    for k in order[1:]:
        x0, y0, x1, y1 = boxes[k]
        dx, dy = x + gap - x0, cy - (y0 + y1) / 2
        for i in frags[k]:
            out[i] = add(pts[i], (dx, dy))
        x += gap + (x1 - x0)
    return out
