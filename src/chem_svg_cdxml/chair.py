"""Chair conformers of single six-membered rings (style-spec.md §14.1).

A chair species is drawn on ChemDraw's chair template (preset `chair.vertices`) or its exact
mirror image (the flipped chair), with each ring substituent axial (vertical)
or equatorial (along the template's measured direction). The rest of the molecule is laid out by
RDKit with the ring and the first substituent atoms pinned.

- Faces: each substituent's side of the ring comes from its atom's chiral tag (faces): the side
  from which the ring, in `ring` order, runs counterclockwise is +1. A substituent on an atom
  without a tag has no face; it goes equatorial (of a geminal pair without tags, the bulkier).
- Conformer: of the two ring flips, the one with the smaller sum of A-values over its axial
  substituents (A_VALUES), unless the spec asks for the other (`flip`) or names axial or
  equatorial atoms.
- Placement: the ring goes onto a template in one of 24 ways (2 templates x 6 rotations x 2
  directions); half of them give each flip. Of those, the fewest crowded atom pairs, then a ring
  heteroatom on the sugar vertex (preset chair.heteroatom_vertex of the flipped template,
  β-D-glucopyranose's O; carbocycles: the unflipped template), then the fewest crossings, then
  the first substituted ring atom farthest right.
- Depth (Atom.z): each ring atom's screen y (lower on the page = nearer: chair_x*'s Z order puts
  an axial bond on a lower ring atom in front of the upper ring bonds it crosses, and the lower
  ring bonds in front of an axial bond from an upper atom); every other atom takes the depth of
  the ring atom it hangs off.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Geometry import Point2D

from .geometry import Point, seg_point_dist, segments_cross
from .preset import Chair

# Conformational free energies (kcal/mol) for an axial substituent on cyclohexane: chemistry
# data, not style numbers. Representative values from E. L. Eliel, S. H. Wilen, Stereochemistry of
# Organic Compounds (Wiley, 1994), Table 11.7; used only to rank the two flips.
A_VALUES = {
    "H": 0.0, "D": 0.006, "F": 0.25, "Cl": 0.53, "Br": 0.48, "I": 0.47,
    "OH": 0.87, "OMe": 0.60, "OAc": 0.71, "OBn": 0.6, "OPh": 0.65, "OEt": 0.6,
    "SH": 1.21, "SMe": 1.04, "NH2": 1.6, "NHMe": 1.3, "NMe2": 2.1, "NHAc": 1.6, "NO2": 1.1,
    "CN": 0.2, "C#CH": 0.41, "CH3": 1.74, "Et": 1.79, "iPr": 2.21, "tBu": 4.9, "vinyl": 1.68,
    "Ph": 2.8, "Bn": 1.68, "CHO": 0.73, "Ac": 1.2, "CO2H": 1.35, "CO2Me": 1.27, "CO2Et": 1.2,
    "CF3": 2.4, "TMS": 2.5, "TES": 2.5, "TBS": 2.5, "TIPS": 2.5, "CH2OH": 1.76,
}
CROWDED_PER_BOND = 0.6  # placement score: non-bonded atoms nearer than this x bond length are crowded (a choice)
SECOND_CHAIR_MAX_MISS = 1.0  # pt: a second chair (§14.3) fitted worse than this can't be drawn there (good fits
# miss by <= 0.21 pt, the rest by >= 5.6: cis-decalin's second ring standing on the wrong pair of bonds; a choice)
CROWDED_LABELED_PER_BOND = 1.0  # ... both labeled (heteroatoms, H): their labels need more room (a choice)


@dataclass
class Placement:
    """The ring on a template: ring[k] sits on vertex (start + direction * k) % 6."""
    ring: list[int]
    flipped: bool
    start: int
    direction: int
    axial: set[int] = field(default_factory=set)  # substituent atom indices drawn axial
    pts: dict[int, Point] = field(default_factory=dict)  # pinned atoms: pt, y down, ring[0] at the origin
    second: list[int] = field(default_factory=list)  # a fused or spiro second ring (§14.3), in ring order
    boat: bool = False  # ring drawn as a boat (§14.3)
    energy: float = 0.0  # A-values over the axial substituents of both rings (systems)
    miss: float = 0.0  # systems: the second chair's fit, worst anchor miss (pt)
    off_tip: bool = False  # systems: the shared atoms miss the host's tips (chair_2_x1.0 joins every pair at a tip)

    @property
    def atoms(self) -> list[int]:
        """Every ring atom drawn on a template: the ring, then the second ring's other atoms."""
        return self.ring + [i for i in self.second if i not in self.ring]


def template(c: Chair, flipped: bool) -> tuple[list[Point], list[bool], list[Point]]:
    """(vertices pt y down, axial up per vertex, equatorial unit vector per vertex, y down). The
    flipped template is the exact mirror: its vertex k mirrors vertex (4 - k) % 6 of the other,
    with its vertex 1 at the origin (preset.Chair)."""
    eq = [(math.cos(math.radians(d)), -math.sin(math.radians(d))) for d in c.equatorial_deg]
    if not flipped:
        return [tuple(v) for v in c.vertices], list(c.axial_up), eq
    m = [(4 - k) % 6 for k in range(6)]
    x0 = c.vertices[m[0]][0]
    return ([(x0 - c.vertices[j][0], c.vertices[j][1]) for j in m], [c.axial_up[j] for j in m],
            [(-eq[j][0], eq[j][1]) for j in m])


def orientation(pts: list[Point]) -> int:
    """+1 if the screen polygon (y down) runs counterclockwise seen from above the chair: its
    vertices read with y up (front = low on the page) turn counterclockwise."""
    area = sum(p[0] * (-q[1]) - q[0] * (-p[1]) for p, q in zip(pts, pts[1:] + pts[:1]))
    return 1 if area > 0 else -1


# --------------------------------------------------------------------------- chemistry


def chair_rings(mol: Chem.Mol) -> list[list[int]]:
    """Six-membered rings in ring order."""
    out = []
    ri = mol.GetRingInfo()
    for ring in ri.AtomRings():
        if len(ring) == 6:
            out.append(_ordered(mol, list(ring)))
    return out


def _ordered(mol: Chem.Mol, ring: list[int]) -> list[int]:
    order, members = [ring[0]], set(ring)
    while len(order) < 6:
        prev = order[-2] if len(order) > 1 else None
        nxt = [n.GetIdx() for n in mol.GetAtomWithIdx(order[-1]).GetNeighbors()
               if n.GetIdx() in members and n.GetIdx() != prev and n.GetIdx() not in order]
        order.append(min(nxt))
    return order


def ring_problem(mol: Chem.Mol, ring: list[int], system: set[int] | None = None) -> str | None:
    """Why `ring` can't be drawn as a chair, or None. `system`: the atoms of a fused or spiro pair of
    rings drawn together (§14.3); an atom in more than one ring is fine when its rings are those."""
    ri = mol.GetRingInfo()
    for i in ring:
        a = mol.GetAtomWithIdx(i)
        if a.GetIsAromatic() or a.GetHybridization() not in (Chem.HybridizationType.SP3,):
            if a.GetSymbol() in ("O", "N", "S") and not a.GetIsAromatic() and all(
                    b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds()):
                continue  # ring O / N / S: no tetrahedral carbon, but single bonds only
            return (f"ring atom {_name(a)} is not sp3 (a chair needs six sp3 ring atoms: no double "
                    "bonds or aromatic atoms in or on the ring, so cyclohexene and benzene are drawn flat)")
        if ri.NumAtomRings(i) > 1 and not (system and all(set(r) <= system for r in ri.AtomRings() if i in r)):
            return (f"ring atom {_name(a)} is in more than one ring: a fused or spiro pair of rings (decalin, "
                    "a spiro chair) is drawn with chair: true or chair: {rings: [[maps], [maps]]}; bridged rings "
                    "and three or more rings are not supported")
    return None


def _name(a: Chem.Atom) -> str:
    return f"{a.GetSymbol()} (map {a.GetAtomMapNum()})" if a.GetAtomMapNum() else f"{a.GetSymbol()} (atom {a.GetIdx() + 1})"


def substituents(mol: Chem.Mol, ring: list[int]) -> dict[int, list[int]]:
    """Ring atom -> its neighbors outside the ring (atoms of `mol`: implicit H not included)."""
    members = set(ring)
    return {i: [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in members]
            for i in ring}


def _ccw(v0, v1, v2, v3) -> bool:
    """Seen from neighbor 0 toward the center, do neighbors 1-3 run counterclockwise? (vectors
    from the center, 3D)."""
    a = [v2[k] - v1[k] for k in range(3)]
    b = [v3[k] - v1[k] for k in range(3)]
    n = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    return sum(n[k] * v0[k] for k in range(3)) > 0


def faces(mol: Chem.Mol, ring: list[int]) -> dict[int, int | None]:
    """Substituent atom -> +1 / -1: its side of the ring (+1: the side from which `ring` runs
    counterclockwise), or None for an atom without a chiral tag. From the chiral tags: the ring is
    put flat (a regular hexagon, counterclockwise in ring order) and the substituent tried on each
    side, keeping the side whose handedness matches the tag."""
    mh = Chem.AddHs(mol)  # every neighbor explicit, so the tag's neighbor order is the bond order
    pos = {r: (math.cos(math.pi / 3 * k), math.sin(math.pi / 3 * k), 0.0) for k, r in enumerate(ring)}
    out: dict[int, int | None] = {}
    for k, i in enumerate(ring):
        a = mh.GetAtomWithIdx(i)
        subs = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in pos]
        tag = a.GetChiralTag()
        heavy = [s for s in subs if s < mol.GetNumAtoms()]
        if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW) or len(subs) != 2:
            out.update({s: None for s in heavy})
            continue
        c = pos[i]
        out_dir = (c[0] * 0.5, c[1] * 0.5)

        def place(s, up):
            return (c[0] + out_dir[0], c[1] + out_dir[1], 1.0 if up else -1.0)
        trial = {subs[0]: place(subs[0], True), subs[1]: place(subs[1], False)}
        nbrs = [n.GetIdx() for n in a.GetNeighbors()]  # bond order
        vec = [tuple(q - p for q, p in zip(trial.get(j) or pos[j], c)) for j in nbrs]
        ok = _ccw(*vec) == (tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        first_up = 1 if ok else -1
        for s, f in ((subs[0], first_up), (subs[1], -first_up)):
            if s < mol.GetNumAtoms():
                out[s] = f
    return out


def a_value(mol: Chem.Mol, ring_atom: int, s: int) -> float:
    """A-value (kcal/mol) of substituent atom s on ring_atom: by abbreviation label, else by
    group (A_VALUES); unknown groups by their first atom and its neighbors."""
    a = mol.GetAtomWithIdx(s)
    if a.HasProp("atomLabel"):
        return A_VALUES.get(a.GetProp("atomLabel"), 1.5)
    sym = a.GetSymbol()
    if sym in ("H", "F", "Cl", "Br", "I"):
        return A_VALUES[sym]
    heavy = [n for n in a.GetNeighbors() if n.GetIdx() != ring_atom and n.GetAtomicNum() > 1]
    if sym == "O":
        if not heavy:
            return A_VALUES["OH"]
        n = heavy[0]
        if any(b.GetBondType() == Chem.BondType.DOUBLE for b in n.GetBonds()):
            return A_VALUES["OAc"]
        return A_VALUES["OMe"]
    if sym == "N":
        if a.GetFormalCharge() > 0:
            return A_VALUES["NO2"]
        return {0: A_VALUES["NH2"], 1: A_VALUES["NHMe"]}.get(len(heavy), A_VALUES["NMe2"])
    if sym == "S":
        return A_VALUES["SH"] if not heavy else A_VALUES["SMe"]
    if sym == "C":
        if a.GetIsAromatic():
            return A_VALUES["Ph"]
        orders = [b.GetBondType() for b in a.GetBonds()]
        if Chem.BondType.TRIPLE in orders:
            return A_VALUES["CN"] if any(n.GetSymbol() == "N" for n in heavy) else A_VALUES["C#CH"]
        if Chem.BondType.DOUBLE in orders:
            if any(n.GetSymbol() == "O" for n in heavy):
                return A_VALUES["CO2Me"] if len(heavy) > 1 else A_VALUES["CHO"]
            return A_VALUES["vinyl"]
        return {0: A_VALUES["CH3"], 1: A_VALUES["Et"], 2: A_VALUES["iPr"]}.get(len(heavy), A_VALUES["tBu"])
    return 1.5


# --------------------------------------------------------------------------- placement


@dataclass
class ChairChoice:
    ring: list[int]
    flip: bool | None = None  # None: the lower-energy flip; True: the other one
    axial: set[int] = field(default_factory=set)  # substituent atoms that must be axial
    equatorial: set[int] = field(default_factory=set)
    start: int | None = None  # ring atom on the right tip of the template


def _axial_set(mol, ring, subs, fc, axial_up, verts, sigma) -> set[int]:
    out = set()
    for k, i in enumerate(ring):
        v = verts[k]
        known = [s for s in subs[i] if fc.get(s) is not None]
        free = [s for s in subs[i] if fc.get(s) is None]
        for s in known:
            if (fc[s] == sigma) == axial_up[v]:
                out.add(s)
        if len(subs[i]) == 2 and len(free) == 2:  # geminal without stereo: the bulkier equatorial
            out.add(min(free, key=lambda s: (a_value(mol, i, s), -s)))
        elif len(subs[i]) == 2 and len(free) == 1:  # the other goes where the known one isn't
            if known[0] not in out:
                out.add(free[0])
    return out


def candidates(mol: Chem.Mol, c: Chair, choice: ChairChoice, bond_length: float,
               fc: dict[int, int | None]) -> list[Placement]:
    """Every placement of the ring (24), with its axial set and pinned positions (pt, y down)."""
    ring = choice.ring
    subs = substituents(mol, ring)
    out = []
    for flipped in (False, True):
        tv, up, eq = template(c, flipped)
        sigma_t = orientation(tv)
        for start, direction in itertools.product(range(6), (1, -1)):
            verts = [(start + direction * k) % 6 for k in range(6)]
            ax = _axial_set(mol, ring, subs, fc, up, verts, sigma_t * direction)
            pl = Placement(ring, flipped, start, direction, ax)
            o = tv[verts[0]]
            for k, i in enumerate(ring):
                p = (tv[verts[k]][0] - o[0], tv[verts[k]][1] - o[1])
                pl.pts[i] = p
                for s in subs[i]:
                    d = (0.0, -1.0 if up[verts[k]] else 1.0) if s in ax else eq[verts[k]]
                    pl.pts[s] = (p[0] + d[0] * bond_length, p[1] + d[1] * bond_length)
            out.append(pl)
    return out


def energy(mol: Chem.Mol, ring: list[int], pl: Placement) -> float:
    subs = substituents(mol, ring)
    return sum(a_value(mol, i, s) for i in ring for s in subs[i] if s in pl.axial)


def _rot(d: Point, deg: float) -> Point:
    c, s_ = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return (d[0] * c - d[1] * s_, d[0] * s_ + d[1] * c)


def second_shell(mol: Chem.Mol, pl: Placement, bond_length: float) -> list[dict[int, Point]]:
    """Ways to place the atoms one bond beyond each substituent (chain_angle 120°: a zigzag on
    from the ring bond): one or two further heavy atoms go at ±60° off the substituent bond's line
    (one: either side, so two choices); three or more are left to RDKit (tBu)."""
    ring = set(pl.atoms)
    options: list[list[dict[int, Point]]] = []
    for i in pl.atoms:
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            s = n.GetIdx()
            if s in ring or n.HasProp("atomLabel"):
                continue
            further = [m.GetIdx() for m in n.GetNeighbors() if m.GetIdx() != i and m.GetAtomicNum() > 1]
            if not further or len(further) > 2 or any(m in pl.pts for m in further):
                continue
            d = ((pl.pts[s][0] - pl.pts[i][0]) / bond_length, (pl.pts[s][1] - pl.pts[i][1]) / bond_length)

            def at(deg):
                r = _rot(d, deg)
                return (pl.pts[s][0] + r[0] * bond_length, pl.pts[s][1] + r[1] * bond_length)
            if len(further) == 1:
                options.append([{further[0]: at(60)}, {further[0]: at(-60)}])
            else:
                options.append([{further[0]: at(60), further[1]: at(-60)}, {further[0]: at(-60), further[1]: at(60)}])
    out = []
    for combo in itertools.product(*options) if options else [()]:
        merged: dict[int, Point] = {}
        for o in combo:
            merged.update(o)
        out.append(merged)
    return out[:16]  # (2 choices per substituent; more than 4 such substituents: the first 16)


def _pinned_layout(mol: Chem.Mol, pts: dict[int, Point], bond_length: float) -> Chem.Mol:
    """A copy of mol laid out by RDKit with `pts` (pt, y down) pinned (1.5 A per bond length, y up)."""
    m = Chem.Mol(mol)
    k = 1.5 / bond_length
    cm = {i: Point2D(p[0] * k, -p[1] * k) for i, p in pts.items()}
    prefer = rdDepictor.GetPreferCoordGen()
    rdDepictor.SetPreferCoordGen(False)  # RDKit's depictor holds coordMap atoms exactly
    try:
        rdDepictor.Compute2DCoords(m, coordMap=cm)
    finally:
        rdDepictor.SetPreferCoordGen(prefer)
    return m


def _score(mol: Chem.Mol, m: Chem.Mol, ring: list[int]) -> tuple[float, int]:
    """(crowding, crossings) of a laid-out copy, in bond lengths (1.5 A). Crowding sums how far
    non-bonded atom pairs come inside CROWDED_PER_BOND (CROWDED_LABELED_PER_BOND when one is
    labeled), and labeled atoms inside CROWDED_PER_BOND of a bond not on them."""
    conf = m.GetConformer()
    pts = [(conf.GetAtomPosition(i).x / 1.5, conf.GetAtomPosition(i).y / 1.5) for i in range(m.GetNumAtoms())]
    labeled = [a.GetSymbol() != "C" or a.HasProp("atomLabel") for a in m.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
    near = {frozenset(b) for b in bonds}
    crowd = 0.0
    members = set(ring)
    for i, j in itertools.combinations(range(len(pts)), 2):
        if frozenset((i, j)) in near or (i in members and j in members):
            continue
        lim = CROWDED_LABELED_PER_BOND if labeled[i] or labeled[j] else CROWDED_PER_BOND
        crowd += max(0.0, lim - math.dist(pts[i], pts[j]))
    for i in range(len(pts)):
        if labeled[i]:
            for a, b in bonds:
                if i not in (a, b):
                    crowd += max(0.0, CROWDED_PER_BOND - seg_point_dist(pts[i], pts[a], pts[b]))
    cross = sum(1 for (a, b), (c, d) in itertools.combinations(bonds, 2)
                if not {a, b} & {c, d} and segments_cross(pts[a], pts[b], pts[c], pts[d]))
    return round(crowd, 6), cross


def choose(mol: Chem.Mol, c: Chair, choice: ChairChoice, bond_length: float) -> tuple[Placement, Chem.Mol]:
    """The placement to draw (module docstring) and mol laid out on it."""
    ring = choice.ring
    fc = faces(mol, ring)
    cands = candidates(mol, c, choice, bond_length, fc)
    # substituents without a face take the one that puts them where the spec asks (axial /
    # equatorial), else equatorial in the preferred flip, so that `flip` moves them axial like the rest
    subs = substituents(mol, ring)
    known_ax = {s for s in choice.axial if fc.get(s) is not None}
    known_eq = {s for s in choice.equatorial if fc.get(s) is not None}
    ok = [p for p in cands if known_ax <= p.axial and not (known_eq & p.axial)] or cands
    p0 = min(ok, key=lambda p: energy(mol, ring, p))
    tv, up, _ = template(c, p0.flipped)
    sigma = orientation(tv) * p0.direction
    for k, i in enumerate(ring):
        v = (p0.start + p0.direction * k) % 6
        free = [s for s in subs[i] if fc.get(s) is None]
        want = {s: s in p0.axial for s in free}
        for s in free:
            if s in choice.axial or s in choice.equatorial:
                want[s] = s in choice.axial
                for t in free:  # a geminal partner goes the other way
                    if t != s and t not in choice.axial and t not in choice.equatorial:
                        want[t] = not want[s]
        for s in free:
            fc[s] = sigma if want[s] == up[v] else -sigma
    cands = candidates(mol, c, choice, bond_length, fc)
    if choice.axial or choice.equatorial:
        cands = [p for p in cands if choice.axial <= p.axial and not (choice.equatorial & p.axial)]
        if not cands:
            raise ValueError("chair: no ring flip puts the requested atoms axial / equatorial "
                             "(their faces come from the SMILES stereo)")
    else:
        energies = sorted({round(energy(mol, ring, p), 6) for p in cands})
        want = energies[-1] if choice.flip else energies[0]
        cands = [p for p in cands if round(energy(mol, ring, p), 6) == want]
    if choice.start is not None:
        tips = {False: 4, True: 3}  # right tip vertex (0-based) of each template
        k0 = ring.index(choice.start)
        cands = [p for p in cands if (p.start + p.direction * k0) % 6 == tips[p.flipped]] or cands
    hetero = [k for k, i in enumerate(ring) if mol.GetAtomWithIdx(i).GetSymbol() != "C"]
    substituted = [k for k, i in enumerate(ring) if substituents(mol, ring)[i]]

    def key(p: Placement, m: Chem.Mol):
        crowd, cross = _score(mol, m, p.atoms)
        verts = [(p.start + p.direction * k) % 6 for k in range(6)]
        if hetero:
            pref = 0 if p.flipped and verts[hetero[0]] == c.heteroatom_vertex - 1 else 1
        else:
            pref = 0 if not p.flipped else 1
        right = -p.pts[ring[substituted[0]]][0] if substituted else 0.0
        return (crowd, pref, cross, round(right, 6))
    scored = []
    for n, p in enumerate(cands):
        for k, extra in enumerate(second_shell(mol, p, bond_length)):
            m = _pinned_layout(mol, {**p.pts, **extra}, bond_length)
            scored.append((key(p, m), n, k, p, m))
    _, _, _, p, m = min(scored, key=lambda t: t[:3])
    return p, m


# --------------------------------------------------------------------------- fused and spiro chairs, boats (§14.3)


@dataclass
class Frame:
    """A chair template placed on the page: per vertex its point (pt, y down), axial unit vector,
    equatorial unit vector (the preset's, 15° snapped), equatorial along the ring bond one removed
    (the chair's own parallel: second rings are fitted to it, so trans-decalin is exact), and
    whether its axial bond points to the template's top face."""
    pts: list[Point]
    axial: list[Point]
    eq: list[Point]
    eq_ring: list[Point]
    up: list[bool]


def _unit(v: Point) -> Point:
    n = math.hypot(*v)
    return (v[0] / n, v[1] / n)


def chair_frame(c: Chair) -> Frame:
    """The unflipped template (the flipped one is its mirror: `_moved(f, mirror=True)`)."""
    tv, up, eq = template(c, False)
    eq_ring = []
    for k in range(6):
        cands = [_unit((tv[(j + 1) % 6][0] - tv[j][0], tv[(j + 1) % 6][1] - tv[j][1])) for j in range(6)
                 if k not in (j, (j + 1) % 6)]
        cands += [(-u[0], -u[1]) for u in cands]
        eq_ring.append(max(cands, key=lambda u: u[0] * eq[k][0] + u[1] * eq[k][1]))
    return Frame(list(tv), [(0.0, -1.0) if u else (0.0, 1.0) for u in up], list(eq), eq_ring, list(up))


def _moved(f: Frame, mirror: bool = False, theta: float = 0.0, origin: Point = (0.0, 0.0),
           shift: Point = (0.0, 0.0)) -> Frame:
    """f mirrored (x -> -x), turned by theta (rad, on the page: y down) about `origin`, then shifted."""
    c, sn = math.cos(theta), math.sin(theta)

    def vec(v):
        x, y = (-v[0], v[1]) if mirror else v
        return (c * x - sn * y, sn * x + c * y)

    def pt(p):
        d = vec((p[0] - origin[0], p[1] - origin[1]))
        return (origin[0] + d[0] + shift[0], origin[1] + d[1] + shift[1])
    return Frame([pt(p) for p in f.pts], [vec(v) for v in f.axial], [vec(v) for v in f.eq],
                 [vec(v) for v in f.eq_ring], list(f.up))


def _fit(f: Frame, anchors: list[tuple[int, Point]]) -> tuple[float, Frame]:
    """The template f turned (no mirror) and shifted so its vertices `anchors` (vertex, target) best
    meet their targets (least squares): (worst miss, placed frame)."""
    n = len(anchors)
    src = [f.pts[k] for k, _ in anchors]
    dst = [t for _, t in anchors]
    cs = (sum(p[0] for p in src) / n, sum(p[1] for p in src) / n)
    cd = (sum(p[0] for p in dst) / n, sum(p[1] for p in dst) / n)
    a = sum((p[0] - cs[0]) * (q[0] - cd[0]) + (p[1] - cs[1]) * (q[1] - cd[1]) for p, q in zip(src, dst))
    b = sum((p[0] - cs[0]) * (q[1] - cd[1]) - (p[1] - cs[1]) * (q[0] - cd[0]) for p, q in zip(src, dst))
    th = math.atan2(b, a)
    g = _moved(f, theta=th, origin=cs, shift=(cd[0] - cs[0], cd[1] - cs[1]))
    return max(math.dist(g.pts[k], t) for k, t in anchors), g


def second_chair(c: Chair, ring2: list[int], fixed: dict[int, Point], targets: dict[int, Point]
                 ) -> list[tuple[Frame, list[int], float]]:
    """A second chair (§14.3: cis- / trans-decalin, a spiro cyclohexane): the template, mirrored or
    not and turned, fitted to the shared atoms (`fixed`) and to the first atoms of its own that leave
    them along the host's axial or equatorial directions (`targets`). Every way to lay ring2 on the
    template that fits within SECOND_CHAIR_MAX_MISS, closest first (ties: unmirrored, then the least
    turn): a spiro ring's two flips both fit. Each: the placed frame, ring2's vertices (the shared
    atoms keep the host's positions) and the worst anchor miss."""
    base = chair_frame(c)
    fits = []
    for mirror in (False, True):
        f = _moved(base, mirror=mirror)
        for start, direction in itertools.product(range(6), (1, -1)):
            verts = [(start + direction * k) % 6 for k in range(6)]
            anchors = [(verts[ring2.index(i)], p) for i, p in {**fixed, **targets}.items()]
            miss, g = _fit(f, anchors)
            a0, b0 = base.axial[0], g.axial[0]
            turn = abs(math.atan2(a0[0] * b0[1] - a0[1] * b0[0], a0[0] * b0[0] + a0[1] * b0[1]))
            if miss <= SECOND_CHAIR_MAX_MISS:
                for i, p in fixed.items():
                    g.pts[verts[ring2.index(i)]] = p
                fits.append(((round(miss, 3), mirror, round(turn, 3)), g, verts, miss))
    return [(g, verts, miss) for _, g, verts, miss in sorted(fits, key=lambda t: t[0])]


def spiro_pentagon(s: Point, ax_end: Point, eq_end: Point) -> tuple[Point, Point]:
    """The other two atoms of a spiro cyclopentane (§14.3): with the spiro atom s and its two ring
    bonds (to ax_end, eq_end), a pentagon of equal bonds symmetric about the bisector of the angle at s.
    Returns (the atom bonded to ax_end, the atom bonded to eq_end)."""
    bl = math.dist(s, ax_end)
    m = ((ax_end[0] + eq_end[0]) / 2, (ax_end[1] + eq_end[1]) / 2)
    e = _unit((eq_end[0] - ax_end[0], eq_end[1] - ax_end[1]))
    out = _unit((m[0] - s[0], m[1] - s[1]))
    half = math.dist(ax_end, eq_end) / 2
    h = math.sqrt(max(0.0, bl * bl - (half - bl / 2) ** 2))
    p = (m[0] - e[0] * bl / 2 + out[0] * h, m[1] - e[1] * bl / 2 + out[1] * h)
    q = (m[0] + e[0] * bl / 2 + out[0] * h, m[1] + e[1] * bl / 2 + out[1] * h)
    return p, q


def boat_frame(c: Chair) -> Frame:
    """The boat (§14.3, user 2026-12-14): the chair template turned so its middle bonds (vertices
    3-4 and 6-1) are horizontal; its base (3, 4, 6, 1) and right tip (5, the stern) are the boat's,
    and the bow is the stern mirrored about the vertical line through the base's centre. Vertex order
    as a ring: bow, 3, 4, stern, 6, 1 (the bow in place of vertex 2). Substituents: the stern keeps
    the chair's axial (up) and equatorial bonds, base vertices 4 and 6 theirs (axial down); the bow
    and base vertices 3 and 1 mirror the stern, 4 and 6. The substituent bonds are the chair's,
    turned with it (user, 2026-12-15: as on a chair turned into line with the boat), so the
    flagpoles lean in and keep the chair's angles to the ring bonds."""
    f = chair_frame(c)
    v = f.pts
    th = -math.atan2(v[3][1] - v[2][1], v[3][0] - v[2][0])
    g = _moved(f, theta=th, origin=v[2], shift=(-v[2][0], -v[2][1]))
    w = g.pts
    cx = (w[0][0] + w[2][0] + w[3][0] + w[5][0]) / 4
    bow = (2 * cx - w[4][0], w[4][1])

    def mx(u):
        return (-u[0], u[1])
    order = [None, 2, 3, 4, 5, 0]  # boat vertex -> chair vertex (None: the bow)
    mirror_of = {0: 3, 1: 2, 5: 4}  # boat vertices: bow <- stern, front-left <- front-right, back-left <- back-right
    pts, ax, eq, eqr, up = [], [], [], [], []
    for k, j in enumerate(order):
        src = order[mirror_of.get(k, k)]
        flip = mx if k in mirror_of else (lambda u: u)
        pts.append(bow if j is None else w[j])
        ax.append(flip(g.axial[src])), eq.append(flip(g.eq[src])), eqr.append(flip(g.eq_ring[src]))
        up.append(g.up[src])
    return Frame(pts, ax, eq, eqr, up)


def boat_neighbors(ring: list[int], i: int) -> list[int]:
    k = ring.index(i)
    return [ring[(k - 1) % 6], ring[(k + 1) % 6]]


def _place_subs(mol: Chem.Mol, ring: list[int], skip: set[int], f: Frame, verts: list[int], sigma: int,
                fc: dict[int, int | None], bond_length: float, pts: dict[int, Point],
                want_axial: set[int], want_eq: set[int], ring_pts: list[Point]) -> set[int]:
    """Substituents of `ring` on frame f: axial or equatorial as their faces say (free ones:
    equatorial, of a geminal pair the bulkier; or as asked); positions into pts. Atoms in `skip`
    (the host ring, for a second ring) are neither placed nor have their substituents placed: a
    shared atom's belong to the host. Returns the axial set."""
    subs = {i: [] if i in skip else [s for s in ss if s not in skip] for i, ss in substituents(mol, ring).items()}
    fc = dict(fc)
    for i in ring:
        free = [s for s in subs[i] if fc.get(s) is None]
        v = verts[ring.index(i)]
        for s in free:
            if s in want_axial or s in want_eq:
                ax = s in want_axial
                fc[s] = sigma if ax == f.up[v] else -sigma
                for t in free:
                    if t != s and t not in want_axial and t not in want_eq:
                        fc[t] = -fc[s]
    axial = _axial_set(mol, ring, subs, fc, f.up, verts, sigma)
    for k, i in enumerate(ring):
        v = verts[k]
        p = ring_pts[k]
        for s in subs[i]:
            d = f.axial[v] if s in axial else f.eq[v]
            pts[s] = (p[0] + d[0] * bond_length, p[1] + d[1] * bond_length)
    return axial


def _calibrated_sigma(mol: Chem.Mol, host: list[int], second: list[int], g: Frame, verts: list[int],
                      pts: dict[int, Point], fc2: dict[int, int | None]) -> int:
    """The second chair's face sense (the sigma of _axial_set), read off the shared atoms: each
    shared atom's bond back into the host is a substituent of the second ring too, axial or
    equatorial there by its direction, on the face its stereo says. The template turned 180° looks
    the same with every up flag inverted, so the ring's own orientation can't tell. Without stereo
    at the shared atoms: the ring's orientation. 0: the shared atoms disagree (a fit that can't be)."""
    votes = set()
    for k, i in enumerate(second):
        if i not in host:
            continue
        v = verts[k]
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            x = n.GetIdx()
            if x not in host or x in second or fc2.get(x) is None:
                continue
            d = _unit((pts[x][0] - pts[i][0], pts[x][1] - pts[i][1]))
            ax_like = abs(d[0] * g.axial[v][0] + d[1] * g.axial[v][1]) > \
                abs(d[0] * g.eq_ring[v][0] + d[1] * g.eq_ring[v][1])
            votes.add(fc2[x] if ax_like == g.up[v] else -fc2[x])
    if not votes:
        return orientation([g.pts[v] for v in verts])
    return votes.pop() if len(votes) == 1 else 0


def system_candidates(mol: Chem.Mol, c: Chair, host: list[int], second: list[int], bond_length: float,
                      want_axial: set[int], want_eq: set[int]) -> list[Placement]:
    """Every placement of a fused or spiro pair (§14.3) with `host` on the template (24 ways): the
    second ring's first atoms are substituents of the host (axial or equatorial by their faces; a
    trans-diaxial fusion can't close and is skipped), then the second ring is fitted to them
    (second_chair, or spiro_pentagon for a five-membered ring) and its own substituents placed."""
    shared = [i for i in host if i in second]
    second_set = set(second)
    fc_h = faces(mol, host)
    subs_h = substituents(mol, host)
    out = []
    base = chair_frame(c)
    for flipped in (False, True):
        f = _moved(base, mirror=flipped)
        for start, direction in itertools.product(range(6), (1, -1)):
            verts = [(start + direction * k) % 6 for k in range(6)]
            o = f.pts[verts[0]]
            ring_pts = [(f.pts[v][0] - o[0], f.pts[v][1] - o[1]) for v in verts]
            sigma = orientation(ring_pts)
            pts: dict[int, Point] = {i: ring_pts[k] for k, i in enumerate(host)}
            ax_h = _place_subs(mol, host, set(), f, verts, sigma, fc_h, bond_length, pts, want_axial, want_eq, ring_pts)
            first = [s for i in shared for s in subs_h[i] if s in second_set]
            if len(shared) == 2 and all(s in ax_h for s in first):
                continue  # trans-diaxial: the second ring can't close
            # where the second ring's first atoms go: along the host's axial, or the chair's own equatorial
            targets = {}
            for s in first:
                i = next(j for j in shared if mol.GetBondBetweenAtoms(j, s))
                v = verts[host.index(i)]
                d = f.axial[v] if s in ax_h else f.eq_ring[v]
                targets[s] = (pts[i][0] + d[0] * bond_length, pts[i][1] + d[1] * bond_length)
            pl = Placement(host, flipped, start, direction, ax_h - second_set, pts, second=second,
                           off_tip=not any(verts[host.index(i)] in (1, 4) for i in shared))
            if len(second) == 5:
                (s0,) = shared
                a = next(s for s in first if s in ax_h)
                e = next(s for s in first if s not in ax_h)
                pts[a], pts[e] = targets[a], targets[e]
                k = second.index(s0)
                nxt = {second[(k + 1) % 5]: second[(k + 2) % 5], second[(k - 1) % 5]: second[(k - 2) % 5]}
                pa, pe = spiro_pentagon(pts[s0], pts[a], pts[e])
                pts[nxt[a]], pts[nxt[e]] = pa, pe  # the pentagon's own substituents: RDKit, ring pinned
            else:
                fc2 = faces(mol, second)
                seen = set()
                host_pl = pl
                for g, v2, miss in second_chair(c, second, {i: pts[i] for i in shared}, targets):
                    r2_pts = [g.pts[v] for v in v2]
                    p2 = dict(pts)
                    for k, i in enumerate(second):
                        p2[i] = r2_pts[k]
                    sigma2 = _calibrated_sigma(mol, host, second, g, v2, p2, fc2)
                    if sigma2 == 0:
                        continue
                    ax2 = _place_subs(mol, second, set(host), g, v2, sigma2, fc2, bond_length, p2, want_axial,
                                      want_eq, r2_pts)
                    if frozenset(ax2) in seen:  # one candidate per conformer of the second ring: its closest fit
                        continue
                    seen.add(frozenset(ax2))
                    pl = Placement(host, flipped, start, direction, host_pl.axial | ax2, p2, second=second,
                                   off_tip=host_pl.off_tip, miss=miss)
                    e2 = sum(a_value(mol, i, s) for i in second if i not in shared
                             for s in substituents(mol, second)[i] if s in ax2)
                    pl.energy = sum(a_value(mol, i, s) for i in host for s in subs_h[i] if s in pl.axial) + e2
                    out.append(pl)
                continue
            pl.energy = sum(a_value(mol, i, s) for i in host for s in subs_h[i] if s in pl.axial)
            out.append(pl)
    return out


def boat_candidates(mol: Chem.Mol, c: Chair, ring: list[int], bond_length: float) -> list[Placement]:
    """The ring on the boat (§14.3) in 24 ways (mirrored or not, 6 starts, 2 directions)."""
    base = boat_frame(c)
    fc = faces(mol, ring)
    out = []
    for mirror in (False, True):
        f = _moved(base, mirror=mirror)
        # the faces' sense: the chair's polygon (the boat's crosses itself), vertex order as the boat's
        chair_pts = _moved(chair_frame(c), mirror=mirror).pts
        ref = [chair_pts[j] for j in (1, 2, 3, 4, 5, 0)]
        for start, direction in itertools.product(range(6), (1, -1)):
            verts = [(start + direction * k) % 6 for k in range(6)]
            o = f.pts[verts[0]]
            ring_pts = [(f.pts[v][0] - o[0], f.pts[v][1] - o[1]) for v in verts]
            sigma = orientation([ref[v] for v in verts])
            pts = {i: ring_pts[k] for k, i in enumerate(ring)}
            ax = _place_subs(mol, ring, set(), f, verts, sigma, fc, bond_length, pts, set(), set(), ring_pts)
            # the ring in boat order: bow first, so depths() finds the tips at ring[0] and ring[3]
            order = [ring[verts.index(v)] for v in range(6)]
            out.append(Placement(order, mirror, start, direction, ax, pts, boat=True))
    return out


def choose_from(mol: Chem.Mol, cands: list[Placement], bond_length: float, flip: bool | None,
                start: int | None, axial: set[int], equatorial: set[int]) -> tuple[Placement, Chem.Mol]:
    """Systems and boats: the asked-for axial / equatorial atoms, then the lower-energy conformer
    (`flip`: the other), then as `choose` (crowding, carbocycle unflipped, crossings, rightmost)."""
    if axial or equatorial:
        cands = [p for p in cands if axial <= p.axial and not (equatorial & p.axial)]
        if not cands:
            raise ValueError("chair: no ring flip puts the requested atoms axial / equatorial "
                             "(their faces come from the SMILES stereo)")
    elif not cands[0].boat:
        energies = sorted({round(p.energy, 6) for p in cands})
        want = energies[-1] if flip else energies[0]
        cands = [p for p in cands if round(p.energy, 6) == want]
    if start is not None:  # that ring atom the host's rightmost (its right tip)
        in_host = [p for p in cands if start in p.ring]
        cands = [p for p in in_host if max(p.pts[i][0] for i in p.ring) == p.pts[start][0]] or in_host or cands
    hetero = any(mol.GetAtomWithIdx(i).GetSymbol() != "C" for p in cands[:1] for i in p.atoms)

    def key(p: Placement, m: Chem.Mol):
        crowd, cross = _score(mol, m, p.atoms)
        pref = 0 if not p.flipped or hetero else 1
        subst = [i for i in p.atoms if any(s not in p.atoms for s in substituents(mol, p.atoms)[i])]
        right = -max(p.pts[i][0] for i in subst) if subst else 0.0
        # chair_2_x1.0: the pair joined at a tip of the host, the second ring on its left
        left = sum(p.pts[i][0] for i in p.second if i not in p.ring) / max(1, len(p.second) - 1) \
            - sum(p.pts[i][0] for i in p.ring) / 6 if p.second else 0.0
        # a pair's rings crossing each other read worse than a crowded substituent (cis-9-methyldecalin)
        return (p.off_tip, cross, crowd, pref, left > 0, round(p.miss, 2), round(right, 6)) if p.second else \
            (crowd, pref, cross, round(right, 6))
    scored = []
    for n, p in enumerate(cands):
        for k, extra in enumerate(second_shell(mol, p, bond_length)):
            m = _pinned_layout(mol, {**p.pts, **extra}, bond_length)
            scored.append((key(p, m), n, k, p, m))
    _, _, _, p, m = min(scored, key=lambda t: t[:3])
    return p, m


def depths(mol: Chem.Mol, ring: list[int], pl: Placement) -> dict[int, float]:
    """Atom index -> depth (module docstring): ring atoms their screen y, the rest that of the ring
    atom they hang off."""
    ring = pl.atoms
    z = {i: pl.pts[i][1] for i in ring}
    if pl.boat:  # the tips sit over the middle of the base: the mean depth of their two base neighbours
        for i in (pl.ring[0], pl.ring[3]):
            z[i] = sum(z[j] for j in boat_neighbors(pl.ring, i)) / 2
    todo = list(ring)
    while todo:
        i = todo.pop()
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j not in z:
                z[j] = z[i]
                todo.append(j)
    return z


def summary(mol: Chem.Mol, pl: Placement) -> str:
    """Which substituents the placement draws axial and which equatorial (render.py prints it, so a
    SMILES stereo slip, cis written as trans, shows without reading the picture). Implicit H aren't atoms."""
    rings = set(pl.atoms)
    subs = [s for i in pl.atoms for s in substituents(mol, pl.atoms)[i] if s not in rings]
    ax = [_name(mol.GetAtomWithIdx(s)) for s in subs if s in pl.axial]
    eq = [_name(mol.GetAtomWithIdx(s)) for s in subs if s not in pl.axial]
    return f"axial: {', '.join(ax) or 'none'}; equatorial: {', '.join(eq) or 'none'}"


def _rings_of(mol: Chem.Mol, size: int | None = None) -> list[list[int]]:
    """Rings (RDKit's SSSR) in ring order, of one size or all."""
    out = []
    for r in mol.GetRingInfo().AtomRings():
        if size is None or len(r) == size:
            out.append(_ordered_n(mol, list(r)))
    return out


def _ordered_n(mol: Chem.Mol, ring: list[int]) -> list[int]:
    order, members = [ring[0]], set(ring)
    while len(order) < len(ring):
        prev = order[-2] if len(order) > 1 else None
        nxt = [n.GetIdx() for n in mol.GetAtomWithIdx(order[-1]).GetNeighbors()
               if n.GetIdx() in members and n.GetIdx() != prev and n.GetIdx() not in order]
        order.append(min(nxt))
    return order


def _system(mol: Chem.Mol, rings: list[list[int]]) -> tuple[list[int], list[int]]:
    """(host, second) of a fused or spiro pair (§14.3), or ValueError. The host is a six-membered ring."""
    a, b = rings
    shared = set(a) & set(b)
    if len(b) == 6 and len(a) != 6:
        a, b = b, a
    if len(a) != 6 or len(b) not in (5, 6):
        raise ValueError("chair: a fused or spiro pair needs a six-membered ring and a five- or six-membered one")
    if len(shared) not in (1, 2):
        raise ValueError("chair: the two rings must share one atom (spiro) or one bond (fused)")
    if len(b) == 5 and len(shared) == 2:
        raise ValueError("chair: a five-membered ring fused to a chair (hydrindane) is not supported; "
                         "spiro five-membered rings are")
    system = set(a) | set(b)
    for r in (a, b):
        if len(r) == 6:
            problem = ring_problem(mol, r, system)
        else:
            problem = next((f"ring atom {_name(mol.GetAtomWithIdx(i))} is aromatic" for i in r
                            if mol.GetAtomWithIdx(i).GetIsAromatic()), None) or next(
                (f"ring atom {_name(mol.GetAtomWithIdx(i))} is in more than one ring outside the pair" for i in r
                 if any(not set(x) <= system for x in mol.GetRingInfo().AtomRings() if i in x)), None)
        if problem:
            raise ValueError(f"chair: {problem}")
    return a, b


def layout(mol: Chem.Mol, c: Chair, bond_length: float, ring: list[int] | None = None, flip: bool | None = None,
           axial: list[int] = (), equatorial: list[int] = (), start: int | None = None,
           rings: list[list[int]] | None = None, boat: bool = False,
           ) -> tuple[Chem.Mol, dict[int, float], Placement]:
    """mol laid out as a chair (1.5 A per bond length, y up), atom depths, and the placement.
    `ring`, `axial`, `equatorial`, `start`: atom-map numbers (ring: its six atoms, needed when
    there is more than one six-membered ring). A fused or spiro pair of rings (§14.3) is drawn
    whole: found by itself, or named by `rings` (two lists of atom maps). `boat`: the ring as a boat."""
    by_map = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}

    def idx(maps, what):
        missing = [m for m in maps if m not in by_map]
        if missing:
            raise ValueError(f"chair: {what}: no atom has map number {', '.join(map(str, missing))}")
        return [by_map[m] for m in maps]
    all_rings = _rings_of(mol)
    pair = None
    if rings:
        named = []
        for r in rings:
            want = set(idx(r, "rings"))
            hit = [x for x in all_rings if set(x) == want]
            if not hit:
                raise ValueError(f"chair: rings: {r} is not a ring of the species")
            named.append(hit[0])
        pair = _system(mol, named)
        r = pair[0]
    else:
        six = chair_rings(mol)
        if ring:
            want = set(idx(ring, "ring"))
            six = [x for x in six if set(x) == want]
            if not six:
                raise ValueError(f"chair: ring {ring} is not a six-membered ring of the species")
        if not six:
            raise ValueError("chair: the species has no six-membered ring")
        if not ring:
            eligible = [x for x in six if _flat_problem(mol, x) is None]
            if len(eligible) == 1 and not boat:
                partners = [x for x in all_rings if x != eligible[0] and set(x) & set(eligible[0])]
                if len(partners) == 1:
                    pair = _system(mol, [eligible[0], partners[0]])
            elif len(eligible) == 2 and 0 < len(set(eligible[0]) & set(eligible[1])) <= 2 and not boat:
                pair = _system(mol, eligible)
            elif any(set(x) & set(y) for x, y in itertools.combinations(eligible, 2)):
                raise ValueError("chair: the six-membered rings are bridged, or three or more are fused: not "
                                 "supported (one ring, or a fused or spiro pair of rings, is)")
            if pair is None:
                six = eligible or six
        if pair is None and len(six) > 1:
            raise ValueError("chair: the species has more than one six-membered ring; name the one to draw "
                             "with chair: {ring: [six atom-map numbers]} (a fused or spiro pair: "
                             "chair: {rings: [[maps], [maps]]})")
        r = pair[0] if pair else six[0]
    if pair is None:
        problem = ring_problem(mol, r)
        if problem:
            raise ValueError(f"chair: {problem}")
    atoms = set(pair[0]) | set(pair[1]) if pair else set(r)
    subs = {s for ss in substituents(mol, list(atoms)).values() for s in ss}
    ax, eq = set(idx(axial, "axial")), set(idx(equatorial, "equatorial"))
    if (ax | eq) - subs:
        raise ValueError("chair: axial / equatorial atoms must be bonded to the ring (substituent atoms)")
    if ax & eq:
        raise ValueError("chair: an atom can't be both axial and equatorial")
    st = None
    if start is not None:
        (st,) = idx([start], "start")
        if st not in atoms:
            raise ValueError("chair: start must be a ring atom")
    if boat:
        if flip or ax or eq:
            raise ValueError("chair: a boat takes no flip, axial or equatorial (its substituents' positions "
                             "come from the SMILES stereo)")
        pl, m = choose_from(mol, boat_candidates(mol, c, r, bond_length), bond_length, None, st, set(), set())
    elif pair:
        host, second = pair
        cands = system_candidates(mol, c, host, second, bond_length, ax, eq)
        if len(second) == 6:
            cands += system_candidates(mol, c, second, host, bond_length, ax, eq)
        pl, m = choose_from(mol, cands, bond_length, flip, st, ax, eq)
    else:
        pl, m = choose(mol, c, ChairChoice(r, flip, ax, eq, st), bond_length)
    return m, depths(mol, pl.atoms, pl), pl


def _flat_problem(mol: Chem.Mol, ring: list[int]) -> str | None:
    """ring_problem without the more-than-one-ring check: is every ring atom sp3 (or a ring O / N / S)?"""
    system = {i for r in mol.GetRingInfo().AtomRings() if set(r) & set(ring) for i in r}
    return ring_problem(mol, ring, system | set(ring))
