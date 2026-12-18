"""Lewis structures (`lewis`): every H an atom and every atom labeled. lewis_layout places the
(acyclic) tree at the preset's lewis.bond_length, each center in its VSEPR shape on a 30 degree grid
(or every bond on a square lattice: geometry lattice); oxidation_states for the oxidation-state view.
chem.from_smiles calls it for a Lewis species."""

from __future__ import annotations

import itertools
import math

from rdkit import Chem

from .chem import LEWIS_SHAPE_PROP, Molecule, nonbonding, set_coords
from .geometry import angle_diff

# Pauling electronegativities (CRC Handbook of Chemistry and Physics, "Electronegativity of the
# Elements"): chemistry constants for Lewis oxidation-state views, not style numbers.
ELECTRONEGATIVITY = {
    "H": 2.20, "Li": 0.98, "Be": 1.57, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98,
    "Na": 0.93, "Mg": 1.31, "Si": 1.90, "P": 2.19, "S": 2.58, "Cl": 3.16, "K": 0.82, "Ca": 1.00,
    "Br": 2.96, "Rb": 0.82, "Sr": 0.95, "I": 2.66, "Cs": 0.79, "Ba": 0.89,
}
LEWIS_MODES = ("shared", "formal_charge", "oxidation_state")
LEWIS_SEARCH_LIMIT = 20000  # lewis_layout: placements tried before settling for the best found


def _atom_name(a: Chem.Atom) -> str:
    return f"{a.GetSymbol()} (map {a.GetAtomMapNum()})" if a.GetAtomMapNum() else \
        f"{a.GetSymbol()} (atom {a.GetIdx() + 1} in the SMILES)"


def oxidation_states(m: Molecule) -> list[int]:
    """Each atom's oxidation state: its formal charge plus, per bond, +order when the other atom
    is more electronegative (ELECTRONEGATIVITY), -order when less, 0 when equal; the bookkeeping
    of Lewis oxidation_state (dots.DotPlacement.bond_dots: the more electronegative atom gets the
    bond's electrons). User decision 2026-10-28: the oxidation_state view draws them."""
    def en(a):
        if a.element not in ELECTRONEGATIVITY:
            raise ValueError(f"lewis oxidation_state: no electronegativity for {a.element} (atom {a.id}); "
                             f"known: {', '.join(ELECTRONEGATIVITY)}")
        return ELECTRONEGATIVITY[a.element]
    out = [a.charge for a in m.atoms]
    for b in m.bonds:
        ea, eb = en(m.atoms[b.a]), en(m.atoms[b.b])
        if ea != eb:
            hi, lo = (b.a, b.b) if ea > eb else (b.b, b.a)
            out[hi] -= b.order
            out[lo] += b.order
    return out


LEWIS_GEOMETRIES = ("vsepr", "lattice")
LEWIS_SHAPES = ("linear", "bent", "trigonal", "square", "tbp", "octahedral", "pbp")


def lewis_domains(a: Chem.Atom) -> tuple[int, int]:
    """(bonds, free domains) of a Lewis atom: its neighbors, and its lone pairs plus one for any
    unpaired electrons (nonbonding: a singlet carbene's two radicals are a pair)."""
    lp, rad = nonbonding(a)
    return a.GetDegree(), lp + (1 if rad else 0)


def lewis_shape_fits(shape: str, bonds: int, free: int) -> bool:
    """Whether `shape` can be drawn for an atom with `bonds` bonds and `free` free domains
    (references/schema/lewis.md, Shapes)."""
    return {"linear": bonds == 2 and free <= 2,
            "bent": bonds == 2 and free <= 2,
            "trigonal": (bonds == 3 and free <= 1) or (bonds == 2 and free == 1),
            "square": 2 <= bonds <= 4 and bonds + free <= 4,
            "tbp": bonds >= 2 and bonds + free == 5 and free <= 3,
            "octahedral": bonds >= 4 and bonds + free == 6,
            "pbp": bonds >= 6 and bonds + free == 7}[shape]


def lewis_default_shape(bonds: int, free: int) -> str | None:
    """The VSEPR default (user decisions 2026-11-30): 2 domains linear, 3 trigonal (bent with a
    free domain), 4 square (AX2E2 straight), 5 trigonal bipyramid, 6 octahedral (projections),
    7 pentagonal bipyramid (IF7; drawn evenly spaced). None for a terminal atom, or when no
    shape fits."""
    if bonds < 2:
        return None
    shape = {2: "linear", 3: "trigonal" if bonds == 3 else "bent", 4: "square", 5: "tbp",
             6: "octahedral", 7: "pbp"}.get(bonds + free)
    return shape if shape and lewis_shape_fits(shape, bonds, free) else None


def lewis_shape_domains(shape: str, bonds: int, free: int) -> tuple[list[float], list[float]]:
    """(bond domains, free domains) of a shape in its own orientation (degrees, counter-clockwise
    from the right, y up). Bonds take the bond domains (`square`: any `bonds` of them, the rest
    free); free domains hold the lone pairs and radicals. Directions are on a 30 degree grid,
    except bent's two pairs, which split the 240 degree gap evenly (50, 130), and pbp's seven
    domains, which no 30 degree grid holds 60 degrees apart: evenly spaced, 360/7 apart, the
    first up (IF7; a free domain, IF6-'s pair, takes the one up). The 2D drawing doesn't tell
    its axial and equatorial domains apart."""
    if shape == "linear":
        return [0.0, 180.0], [90.0, 270.0][:free]
    if shape == "bent" or (shape == "trigonal" and bonds == 2):
        return [210.0, 330.0], {0: [], 1: [90.0], 2: [50.0, 130.0]}[free]
    if shape == "trigonal" and free:  # a pair beside three bonds (ammonia drawn flat): in a 120 degree gap
        return [0.0, 120.0, 240.0], [60.0]
    if shape == "trigonal":  # up first (formaldehyde's C=O; user decision 2026-12-01)
        return [90.0, 210.0, 330.0], []
    if shape == "square":
        return [0.0, 180.0, 90.0, 270.0], []
    if shape == "tbp":  # axial 90 / 270, equatorial 180 / 30 / 330; free domains equatorial
        eq = {0: [], 1: [180.0], 2: [30.0, 330.0], 3: [180.0, 30.0, 330.0]}[free]
        return [d for d in (90.0, 270.0, 180.0, 30.0, 330.0) if d not in eq], eq
    if shape == "pbp":
        dom = [round(90.0 + k * 360.0 / 7.0, 6) % 360.0 for k in range(7)]
        return dom[free:], dom[:free]
    eq = {0: [], 1: [90.0], 2: [90.0, 270.0]}[free]  # octahedral: free domains trans
    return [d for d in (90.0, 270.0, 30.0, 150.0, 210.0, 330.0) if d not in eq], eq


def _lewis_shape(a: Chem.Atom, geometry: str, overrides: dict[int, str], where: str) -> str | None:
    """Atom a's Lewis shape: the per-atom override (by atom map), else the default for its
    domains; None for terminal atoms and `lattice` (every atom a square cross)."""
    bonds, free = lewis_domains(a)
    shape = overrides.get(a.GetAtomMapNum()) if a.GetAtomMapNum() else None
    if shape is not None:
        if bonds < 2:
            raise ValueError(f"{where}shapes: atom {_atom_name(a)} is terminal; only atoms with 2 or more "
                             "bonds have a shape")
        if not lewis_shape_fits(shape, bonds, free):
            can = [s for s in LEWIS_SHAPES if lewis_shape_fits(s, bonds, free)]
            raise ValueError(f"{where}shapes: {shape} does not fit atom {_atom_name(a)} ({bonds} bonds, "
                             f"{free} lone pair{'s' if free != 1 else ''} or radical); it can be "
                             f"{', '.join(can) if can else 'none of ' + ', '.join(LEWIS_SHAPES)}")
        return shape
    if geometry == "lattice" or bonds < 2:
        return None
    shape = lewis_default_shape(bonds, free)
    if shape is None:
        raise ValueError(f"{where}atom {_atom_name(a)} has {bonds} bonds and {free} lone pairs or radicals; "
                         "a Lewis structure draws at most 7 electron domains (VSEPR shapes up to octahedral, "
                         "and pbp for 6 or 7 bonds)")
    return shape


def _ccw_key(d: float) -> tuple[float, float]:
    """Sort key: up first, then right (degrees, y up)."""
    return round(-math.sin(math.radians(d)), 9), round(-math.cos(math.radians(d)), 9)


def lewis_layout(mol: Chem.Mol, bond_length: float, name: str = "", geometry: str = "vsepr",
                 shapes: dict[int, str] | None = None) -> None:
    """Lewis structure layout: every bond `bond_length` long, whatever its order. Acyclic
    molecules only.

    - geometry `lattice` (user decision 2026-10-26): every bond on a square lattice, at most 4
      neighbors per atom.
    - geometry `vsepr` (user decisions 2026-11-30): each atom with 2 or more bonds takes a shape
      (lewis_default_shape from its domains, or `shapes`: atom map -> shape) and its bonds point
      along that shape's bond domains (lewis_shape_domains); every direction is on a 30 degree
      grid but pbp's (IF7: 360/7 apart). The shape is stored on the atom (LEWIS_SHAPE_PROP) for draw_mol's lone pairs.
    - Root: the heavy-atom tree center (least eccentricity; ties: more neighbors, then lower
      index). Its heavy neighbors take the shape's bond domains in order (lattice: right, left,
      up, down; trigonal: up first, to a multiply bonded neighbor, user decision 2026-12-01);
      H atoms fill what is left.
    - Each other atom: its shape turned so one bond domain points back at its parent (tbp: an
      axial one first); its largest heavy branch continues as straight as the shape allows, the
      others go up then down (right then left); H atoms fill the remaining directions.
    - Two atoms never come within 0.6 bond lengths. Non-bonded atoms one step apart would look
      bonded: the search (preferred orders first, every order of an atom's heavy branches) keeps
      the placement with the fewest such pairs; draw_mol keeps their facing sides free of lone
      pairs. A methyl next to a three-way lattice center cannot avoid one.
    Writes the conformer (pt, SVG frame flipped as set_coords expects)."""
    where = f"lewis {name}: " if name else "lewis: "
    if geometry not in LEWIS_GEOMETRIES:
        raise ValueError(f"{where}geometry must be one of {', '.join(LEWIS_GEOMETRIES)} (got {geometry!r})")
    shapes = dict(shapes or {})
    maps = {a.GetAtomMapNum() for a in mol.GetAtoms()} - {0}
    for m in sorted(set(shapes) - maps):
        raise ValueError(f"{where}shapes: no atom has map number {m}")
    for m, s in shapes.items():
        if s not in LEWIS_SHAPES:
            raise ValueError(f"{where}shapes: {m}: {s!r} is not a shape ({', '.join(LEWIS_SHAPES)})")
    if mol.GetRingInfo().NumRings():
        a = next(a for a in mol.GetAtoms() if a.IsInRing())
        raise ValueError(f"{where}rings are not supported (atom {_atom_name(a)} is in a ring); "
                         "Lewis structures are drawn for acyclic molecules only")
    if geometry == "lattice":
        for a in mol.GetAtoms():
            if a.GetDegree() > 4 and a.GetAtomMapNum() not in shapes:
                raise ValueError(f"{where}atom {_atom_name(a)} has {a.GetDegree()} neighbors; the square lattice "
                                 "places at most 4 (one per side); geometry: vsepr places up to 6")
    n = mol.GetNumAtoms()
    shape_of: dict[int, str | None] = {a.GetIdx(): _lewis_shape(a, geometry, shapes, where) for a in mol.GetAtoms()}
    nbrs = [[x.GetIdx() for x in a.GetNeighbors()] for a in mol.GetAtoms()]
    heavy = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1} or set(range(n))

    def ecc(i: int) -> int:
        dist, todo = {i: 0}, [i]
        while todo:
            j = todo.pop(0)
            for k in nbrs[j]:
                if k in heavy and k not in dist:
                    dist[k] = dist[j] + 1
                    todo.append(k)
        return max(dist.values())
    root = min(sorted(heavy), key=lambda i: (ecc(i), -len(nbrs[i])))

    parent, order, todo = {root: None}, [], [root]
    while todo:  # breadth-first; atoms not reached are in other fragments
        i = todo.pop(0)
        order.append(i)
        for k in nbrs[i]:
            if k not in parent:
                parent[k] = i
                todo.append(k)
    if len(order) != n:
        raise ValueError(f"{where}draw each molecule of a salt or mixture as its own species")

    def size(i: int) -> tuple[int, int]:  # (heavy atoms, all atoms) in the branch from i
        out, stack = [0, 0], [i]
        while stack:
            j = stack.pop()
            out[0] += j in heavy
            out[1] += 1
            stack += [k for k in nbrs[j] if parent.get(k) == j]
        return out[0], out[1]
    def order_of(i: int, k: int) -> float:
        return mol.GetBondBetweenAtoms(i, k).GetBondTypeAsDouble()
    kids = {i: sorted((k for k in nbrs[i] if parent[k] == i), key=lambda k: (k not in heavy, [-x for x in size(k)], k))
            for i in order}
    if shape_of[root] == "trigonal":  # a trigonal root's multiple bond goes up (H2C=O, nitrate, acetic acid)
        kids[root].sort(key=lambda k: (k not in heavy, -order_of(root, k)))

    def bond_domains(i: int) -> list[float]:
        s = shape_of[i]
        if s is None:  # lattice, or a terminal atom: today's square cross
            return [0.0, 180.0, 90.0, 270.0]
        return lewis_shape_domains(s, *lewis_domains(mol.GetAtomWithIdx(i)))[0]

    def directions(i: int, into: float | None):
        """Each set of directions atom i's children may take (degrees, y up), preferred first:
        the shape turned (and mirrored) so a bond domain points back at the parent."""
        dom = bond_domains(i)
        if into is None:
            yield dom
            return
        back, seen = (into + 180.0) % 360.0, set()
        for k in range(len(dom)):
            for sgn in (1.0, -1.0):
                rot = back - sgn * dom[k]
                rest = [(sgn * d + rot) % 360.0 for j, d in enumerate(dom) if j != k]
                rest = [round(d, 6) % 360.0 for d in rest]
                key = tuple(sorted(rest))
                if key in seen:
                    continue
                seen.add(key)
                yield sorted(rest, key=lambda d: (round(abs(angle_diff(d, into)), 6), _ccw_key(d)))

    def options(i: int, into: float | None):
        """Each way to give atom i's children directions: heavy children over every ordering
        (preferred first), H children in the remaining directions in order."""
        hv = [k for k in kids[i] if k in heavy]
        hs = [k for k in kids[i] if k not in heavy]
        for dirs in directions(i, into):
            if len(dirs) < len(hv) + len(hs):
                continue
            for perm in itertools.permutations(dirs, len(hv)):
                rest = [d for d in dirs if d not in perm]
                yield list(zip(hv, perm)) + list(zip(hs, rest))

    def step(d: float) -> tuple[float, float]:
        r = math.radians(d)
        return round(math.cos(r), 12) + 0.0, round(math.sin(r), 12) + 0.0

    pos: dict[int, tuple[float, float]] = {root: (0.0, 0.0)}  # y up
    ang: dict[int, float | None] = {root: None}  # direction from the parent
    best: list = [None, None]  # (cost, positions)
    tried = [0]

    def search(k: int, cost: int) -> None:
        if best[0] is not None and (cost >= best[0] or best[0] == 0):
            return
        if k == len(order):
            best[0], best[1] = cost, dict(pos)
            return
        tried[0] += 1
        if tried[0] > LEWIS_SEARCH_LIMIT and best[0] is not None:
            return
        i = order[k]
        pi = pos[i]
        for opt in options(i, ang[i]):
            new = {c: tuple(a + b for a, b in zip(pi, step(d))) for c, d in opt}
            pts = list(new.values())
            if any(math.dist(p, q) < 0.6 for p in pts for q in pos.values()) or \
                    any(math.dist(p, q) < 0.6 for x, p in enumerate(pts) for q in pts[x + 1:]):
                continue
            added = sum(1 for p in pts for j, q in pos.items() if j != i and math.dist(p, q) < 1.05)
            for c, d in opt:
                pos[c], ang[c] = new[c], d
            search(k + 1, cost + added)
            for c, _ in opt:
                del pos[c], ang[c]
    search(0, 0)
    if best[1] is None:
        raise ValueError(f"{where}no layout keeps every atom apart (too many branches around one center, as in "
                         "neopentane); draw it with bond lines instead")
    if mol.GetNumConformers() == 0:
        mol.AddConformer(Chem.Conformer(n), assignId=True)
    set_coords(mol, [(best[1][i][0] * bond_length, -best[1][i][1] * bond_length) for i in range(n)])
    for a in mol.GetAtoms():
        if shape_of[a.GetIdx()] is not None:
            a.SetProp(LEWIS_SHAPE_PROP, shape_of[a.GetIdx()])
        elif a.HasProp(LEWIS_SHAPE_PROP):
            a.ClearProp(LEWIS_SHAPE_PROP)
