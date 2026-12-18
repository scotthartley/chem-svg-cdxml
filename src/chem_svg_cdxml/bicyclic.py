"""Bridged bicyclic ring systems on ChemDraw's templates (style-spec.md §23; bicyclic_x1.0).

A species whose ring system is a bridged bicycle with a template (norbornane [2.2.1],
bicyclo[2.2.2]octane, [3.2.1], [3.3.1]: preset `bicyclic`) is drawn on it, whatever its elements
(tropane, camphor, quinuclidine, cocaine). `bicyclic: false` in the spec keeps RDKit's layout;
`bicyclic: flat` draws [2.2.1] and [2.2.2] cages on their flat views (the two longest bridges a
hexagon).

- Cage: the atoms of the ring system, two bridgeheads (three ring bonds each) and three bridges
  between them, of at least one atom (a bond between the bridgeheads is a fused ring, not a cage).
- Placement: the cage goes onto the template (or its mirror image in x) in every way the cage maps
  onto itself (the bridgeheads swapped, bridges of one length exchanged).
- Stereo: RDKit's 3D embedding (ETKDG, the SMILES stereo kept) is fitted to each placement (a
  linear map, least squares); the axis it leaves out is the depth, toward the viewer. A placement
  is kept only if its depths put the template's front bond in front of the bond it crosses (the
  flat norbornane: the wedged bridge toward the viewer), so the drawing shows the molecule's
  configuration, not its mirror image. Atom depths (Atom.z) are the fitted ones.
- Substituents: a bridgehead's bond runs along the axis from the other bridgehead (where it points
  in 3D: camphor's methyl at 180°); another cage atom's points away from its cage neighbours (the
  opposite of their unit vectors' sum: camphor's C=O, tropane's N-methyl). Both on the 30° grid
  unless that comes within 30° of a cage bond. Two substituents, or one on a stereocenter, take the two
  slots `geminal_deg` apart about that line (camphor's gem-dimethyl); which goes where follows the
  3D fit (exo, endo). Atoms further out are laid out by RDKit with these pinned (chair.py's way).
  A species without stereo (no chiral tags) may be drawn as either mirror image: a placement whose
  depths disagree takes them negated (the mirror image's).
- Choice: of the placements kept, the fewest crossings outside the cage's own (a substituent across
  a cage bond), then the least crowded (chair._score's measure, the template's own label-bond
  overlaps left out; to 0.1 bond length), then a heteroatom bridgehead on the front
  bond's end (quinuclidine's N), then the substituents nearest the viewer (camphor's methyl and
  C=O on the front bond), then the template unmirrored (`flip_h`: mirrored). Before crowding, a
  species drawn from another cage (a product from its reactant: chem._layout's correspondence)
  keeps that one's placement (the matched atoms on the same vertices, the same mirror) unless that
  crowds it more than KEEP_CROWD (camphor to isoborneol keeps it).
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem import AllChem

from .chair import CROWDED_LABELED_PER_BOND, CROWDED_PER_BOND, Placement, pinned_pt_layout, second_shell
from .geometry import Point, screen_dir, seg_point_dist, segments_cross, unit
from .graph import reach
from .preset import Bicyclic, BicyclicTemplate

PAIR_DIR = "_cagePairDir"  # atom prop: a bridgehead heteroatom's lone pair, deg ccw from +x (y up), along the cage axis
CAGE_WEDGE = "_cageWedge"  # bond prop: a template wedge (flat norbornane's bridge), its narrow atom's index
SNAP_DEG = 30.0  # substituent directions snap to this grid (camphor, tropane: 90, 180, 270, 45 / 135 about 90)
EMBED_CONFS = 10  # conformers embedded for the 3D fit (a choice)
VIEWS = ("perspective", "flat")
KEEP_CROWD = 0.5  # bond lengths: a product keeps its reactant's placement unless that crowds it more than this (a choice)


@dataclass
class Cage:
    heads: list[int]  # the two bridgeheads
    bridges: list[list[int]]  # each from heads[0] to heads[1], longest first
    placed: list[int] | None = None  # after layout: the atoms in template vertex order
    mirror: bool = False  # ... on the template's mirror image
    fused: list[list[int]] = field(default_factory=list)  # rings fused onto a bridge bond: atoms in ring order, its two cage atoms first
    view: str = "perspective"  # after layout: the view drawn (a fused ring: flat, whatever the spec asked)

    @property
    def lengths(self) -> tuple[int, int, int]:
        return tuple(len(b) for b in self.bridges)

    @property
    def atoms(self) -> list[int]:
        return self.heads + [i for b in self.bridges for i in b]

    def name(self) -> str:
        return "bicyclo[" + ".".join(map(str, self.lengths)) + "]"


@dataclass
class CagePlacement:
    order: list[int]  # atom indices in template vertex order
    mirror: bool
    pts: dict[int, Point] = field(default_factory=dict)  # pt, y down
    depth: dict[int, float] = field(default_factory=dict)
    fit: object = None  # 3x2 map from 3D (A) to the template (bond lengths, y up), or None


# --------------------------------------------------------------------------- the cage


def _ring_systems(mol: Chem.Mol) -> list[set[int]]:
    adj: dict[int, set[int]] = {}
    for b in mol.GetBonds():
        if b.IsInRing():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            adj.setdefault(i, set()).add(j)
            adj.setdefault(j, set()).add(i)
    seen, out = set(), []
    for s in sorted(adj):
        if s in seen:
            continue
        comp = reach(s, adj.__getitem__)
        seen |= comp
        out.append(comp)
    return out


def _ring_adj(mol: Chem.Mol, system: set[int]) -> dict[int, list[int]]:
    return {i: sorted(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                      if n.GetIdx() in system and mol.GetBondBetweenAtoms(i, n.GetIdx()).IsInRing())
            for i in system}


def bridged_systems(mol: Chem.Mol) -> list[set[int]]:
    """Ring systems with two rings sharing three or more atoms (chem.bridged_atoms' test)."""
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()]
    out = []
    for sysm in _ring_systems(mol):
        rs = [r for r in rings if r <= sysm]
        if any(len(a & b) >= 3 for a, b in itertools.combinations(rs, 2)):
            out.append(sysm)
    return out


def find(mol: Chem.Mol) -> Cage | None:
    """The molecule's bridged bicyclic cage, or None (no bridged system, more than one, or a
    polycycle: adamantane, morphine). A cage with other rings fused onto a bond of a bridge (a
    Diels–Alder adduct of a cyclic dienophile: furan + maleic anhydride) is found with them in
    Cage.fused (M5 r7)."""
    systems = bridged_systems(mol)
    if len(systems) != 1:
        return None
    system = systems[0]
    c = _bicycle(mol, system)
    if c is not None:
        return c
    rings = [list(r) for r in mol.GetRingInfo().AtomRings() if set(r) <= system]
    for a, b in itertools.combinations(rings, 2):
        if len(set(a) & set(b)) < 3:
            continue
        core = set(a) | set(b)
        c = _bicycle(mol, core)
        if c is None:
            continue
        edges = {frozenset(p) for br in c.bridges for p in zip(br, br[1:])}
        others = [r for r in rings if not set(r) <= core]
        if not others or any(len(set(r) & core) != 2 or frozenset(set(r) & core) not in edges for r in others):
            continue
        outside = [set(r) - core for r in others]
        if any(x & y for x, y in itertools.combinations(outside, 2)) or core.union(*outside) != system:
            continue  # rings fused on each other or bridging further: a polycycle
        c.fused = [_from_shared(r, core) for r in others]
        on_fused = {i for r in c.fused for i in r[:2]}  # of bridges of one length, those carrying a fused ring first (on the hexagon)
        c.bridges.sort(key=lambda p: (-len(p), not on_fused & set(p)))
        return c
    return None


def _from_shared(ring: list[int], core: set[int]) -> list[int]:
    """A fused ring's atoms in ring order, its two cage atoms first."""
    n = len(ring)
    k = next(k for k in range(n) if ring[k] in core and ring[(k + 1) % n] in core)
    return [ring[(k + j) % n] for j in range(n)]


def _bicycle(mol: Chem.Mol, system: set[int]) -> Cage | None:
    """These ring atoms as a bridged bicycle (two bridgeheads, three bridges), or None."""
    adj = _ring_adj(mol, system)
    nbonds = sum(len(v) for v in adj.values()) // 2
    heads = [i for i in sorted(system) if len(adj[i]) == 3]
    if nbonds != len(system) + 1 or len(heads) != 2 or any(len(adj[i]) not in (2, 3) for i in system):
        return None
    a, b = heads
    bridges = []
    for first in adj[a]:
        path, prev, cur = [], a, first
        while cur != b:
            path.append(cur)
            prev, cur = cur, next(w for w in adj[cur] if w != prev)
        bridges.append(path)
    if any(not p for p in bridges):
        return None
    bridges.sort(key=lambda p: -len(p))
    return Cage([a, b], bridges)


def _automorphisms(c: Cage):
    n = c.lengths
    for perm in itertools.permutations(range(3)):
        if all(n[perm[k]] == n[k] for k in range(3)):
            for swap in (False, True):
                heads = c.heads[::-1] if swap else c.heads
                bridges = [c.bridges[perm[k]][::-1] if swap else c.bridges[perm[k]] for k in range(3)]
                yield heads + [i for p in bridges for i in p]


def _template_bonds(t: BicyclicTemplate, lengths: tuple[int, int, int]) -> list[tuple[int, int]]:
    """Vertex pairs bonded in a template: each bridge A -> ... -> B."""
    out, k = [], 2
    for n in lengths:
        path = [0] + list(range(k, k + n)) + [1]
        out += list(zip(path, path[1:]))
        k += n
    return out


def _crossings(t: BicyclicTemplate, lengths) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """(front, rear) vertex pairs: each template front bond and the cage bond it crosses."""
    bonds = _template_bonds(t, lengths)
    v = t.vertices
    out = []
    for f in t.front:
        for r in bonds:
            if not set(f) & set(r) and segments_cross(v[f[0]], v[f[1]], v[r[0]], v[r[1]]):
                out.append((tuple(f), r))
    return out


# --------------------------------------------------------------------------- 3D


def embed(mol: Chem.Mol):
    """Heavy-atom 3D coordinates (list of xyz) with the SMILES stereo, or None: the lowest MMFF
    energy of EMBED_CONFS conformers (one embedding can leave a ring a twist boat: cocaine's piperidine)."""
    try:
        m = Chem.AddHs(Chem.Mol(mol))
        ids = list(AllChem.EmbedMultipleConfs(m, EMBED_CONFS, randomSeed=0xC0FFEE))
        if not ids:
            ids = list(AllChem.EmbedMultipleConfs(m, EMBED_CONFS, randomSeed=0xC0FFEE, useRandomCoords=True))
        if not ids:
            return None
        best = ids[0]
        try:
            res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=500)
            if res and all(len(r) == 2 for r in res) and all(r[0] == 0 or r[0] == 1 for r in res):
                best = ids[min(range(len(ids)), key=lambda k: res[k][1])]
        except Exception:  # no MMFF parameters (a metal, a dummy): the first embedding
            pass
        pos = m.GetConformer(best).GetPositions()
        return [tuple(pos[i]) for i in range(mol.GetNumAtoms())]
    except Exception:  # a dummy or label atom RDKit can't embed
        return None


def _fit(xyz, order: list[int], verts: list[Point]):
    """Least-squares linear map (with translation) from the cage's 3D points to the template
    vertices (y up): (3x2 matrix M, 3D centroid, 2D centroid, depth unit vector)."""
    import numpy as np
    P = np.array([xyz[i] for i in order])
    W = np.array(verts)
    c3, c2 = P.mean(0), W.mean(0)
    M, *_ = np.linalg.lstsq(P - c3, W - c2, rcond=None)
    n = np.cross(M[:, 0], M[:, 1])
    n = n / np.linalg.norm(n)
    return M, c3, c2, n


# --------------------------------------------------------------------------- placements


def _deg_diff(a: float, b: float) -> float:
    return abs((a - b + 180) % 360 - 180)


def _bisector(p: Point, nbrs: list[Point]) -> float:
    """Degrees (ccw from +x, y up) of the line away from a cage atom's cage neighbours (pt, y down),
    snapped to SNAP_DEG unless that comes within SNAP_DEG of a cage bond."""
    us = [unit((q[0] - p[0], p[1] - q[1])) for q in nbrs]  # y up
    s = (-sum(u[0] for u in us), -sum(u[1] for u in us))
    if math.hypot(*s) < 1e-6:
        s = (-us[0][1], us[0][0])
    return _snapped(math.degrees(math.atan2(s[1], s[0])), p, nbrs)


def _snapped(raw: float, p: Point, nbrs: list[Point]) -> float:
    """raw (degrees, y up) on the SNAP_DEG grid, unless that comes within SNAP_DEG of a cage bond."""
    snapped = round(raw / SNAP_DEG) * SNAP_DEG
    bonds = [math.degrees(math.atan2(p[1] - q[1], q[0] - p[0])) for q in nbrs]
    if min(_deg_diff(snapped, b) for b in bonds) < SNAP_DEG - 1e-6:
        return raw
    return snapped


def _substituents(mol: Chem.Mol, cage: set[int], i: int) -> list[int]:
    return [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in cage]


def _is_stereo(mol: Chem.Mol, i: int) -> bool:
    return mol.GetAtomWithIdx(i).GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                                    Chem.ChiralType.CHI_TETRAHEDRAL_CCW)


def scale(params: Bicyclic, view: str) -> float:
    """The perspective templates' scale: norbornane's foreshortened two-atom bridge bond (0.750 of a
    bond length as ChemDraw draws it) at the bond length, so a double bond there reads as one; every
    perspective cage the same (user, 2026-12-15). The flat views as drawn."""
    if view != "perspective":
        return 1.0
    v = params.b221.vertices
    return 1.0 / min(math.dist(v[a], v[b]) for a, b in _template_bonds(params.b221, (2, 2, 1)))


CHAIR_MAX_MISS = 0.15  # x the ring's bond length: a cage ring that fits the chair template this well is a chair (a choice;
# [3.2.1] and [3.3.1]'s six-rings fit within 0.01 and 0.11, [2.2.2]'s boats miss by 0.50)


def chair_dirs(c: Cage, pl: "CagePlacement", chair, unit_len: float) -> dict[int, tuple[Point, Point, list[int]]]:
    """Atom -> (axial, equatorial unit vectors (pt, y down), its chair ring) for the atoms of the longer bridges on a
    six-membered cage ring that is a chair (the chair template, turned, scaled and mirrored as needed,
    fitted within CHAIR_MAX_MISS): the template's axial bond and its equatorial along the ring bond one
    removed (style-spec.md §14.1, as a decalin's second ring). The one-atom bridge keeps its own rule."""
    from .chair import chair_frame, moved
    if chair is None:
        return {}
    base = chair_frame(chair)
    out: dict[int, tuple[Point, Point, list[int]]] = {}
    for x, y in itertools.combinations(range(3), 2):
        ring = [c.heads[0]] + list(c.bridges[x]) + [c.heads[1]] + list(reversed(c.bridges[y]))
        if len(ring) != 6:
            continue
        dst = [complex(*pl.pts[i]) for i in ring]
        cd = sum(dst) / 6
        best = None
        for mirror in (False, True):
            f = moved(base, mirror=mirror)
            for start, d in itertools.product(range(6), (1, -1)):
                vs = [(start + d * k) % 6 for k in range(6)]
                src = [complex(*f.pts[v]) for v in vs]
                cs = sum(src) / 6
                a = [p - cs for p in src]
                b = [q - cd for q in dst]
                s = sum(p.conjugate() * q for p, q in zip(a, b)) / sum(abs(p) ** 2 for p in a)
                miss = max(abs(s * p - q) for p, q in zip(a, b))
                if best is None or miss < best[0]:
                    best = (miss, f, vs, s / abs(s))
        miss, f, vs, r = best
        if miss > CHAIR_MAX_MISS * unit_len:
            continue
        for k, i in enumerate(ring):
            if i in c.heads or len(c.bridges[2]) == 1 and i in c.bridges[2]:
                continue
            ax, eq = complex(*f.axial[vs[k]]) * r, complex(*f.eq_ring[vs[k]]) * r
            out[i] = ((ax.real, ax.imag), (eq.real, eq.imag), ring)
    return out


def _deg(u: Point) -> float:
    """Degrees (ccw from +x, y up) of a unit vector (y down)."""
    return math.degrees(math.atan2(-u[1], u[0]))


def placements(mol: Chem.Mol, c: Cage, t: BicyclicTemplate, params: Bicyclic, bond_length: float,
               xyz, view: str = "perspective", chair=None) -> list[CagePlacement]:
    """Every placement of the cage on the template whose depths agree with it (module docstring),
    with its cage atoms and first substituent atoms placed."""
    import numpy as np
    sc = scale(params, view)
    crossings = _crossings(t, c.lengths)
    heads_wedged = [(w[0], w[1]) for w in t.wedges]
    cage = set(c.atoms)
    chiral = any(_is_stereo(mol, i) for i in range(mol.GetNumAtoms()))
    out = []
    for mirror in (False, True):
        sx = -1.0 if mirror else 1.0
        verts = [(sx * x * sc, y * sc) for x, y in t.vertices]  # bond lengths, y down
        for order in _automorphisms(c):
            pl = CagePlacement(order, mirror)
            pl.pts = {a: (v[0] * bond_length, v[1] * bond_length) for a, v in zip(order, verts)}
            if xyz is not None:
                M, c3, _, n = _fit(xyz, order, [(x, -y) for x, y in verts])
                z = {a: float((np.array(xyz[a]) - c3) @ n) for a in range(mol.GetNumAtoms())}
                vz = [z[a] for a in order]
                ok = all(vz[f[0]] + vz[f[1]] > vz[r[0]] + vz[r[1]] for f, r in crossings) and \
                    all(vz[w[1]] > vz[w[0]] for w in heads_wedged)
                if not ok and chiral:
                    continue
                if not ok:  # no stereo in the SMILES: the mirror-image molecule, whose depths are these negated
                    z = {a: -v for a, v in z.items()}
                pl.fit, pl.depth = M, z
            _place_substituents(mol, c, pl, params, bond_length, xyz, view,
                                chair_dirs(c, pl, chair, sc * bond_length))
            out.append(pl)
    return out


def _place_substituents(mol, c: Cage, pl: CagePlacement, params: Bicyclic, bond_length: float, xyz,
                        view: str = "perspective", chairs: dict | None = None):
    import numpy as np
    chairs = chairs or {}
    cage = set(c.atoms)
    for i in pl.order:
        subs = _substituents(mol, cage, i)
        if not subs:
            continue
        nbrs = [pl.pts[j] for j in _ring_neighbors(mol, cage, i)]
        if len(nbrs) == 3:  # a bridgehead: along the axis from the other bridgehead (its bond in 3D)
            other = pl.pts[pl.order[1] if i == pl.order[0] else pl.order[0]]
            mid = _snapped(math.degrees(math.atan2(other[1] - pl.pts[i][1], pl.pts[i][0] - other[0])),
                           pl.pts[i], nbrs)
        else:
            mid = _bisector(pl.pts[i], nbrs)
        half = params.geminal_deg / 2
        double = any(mol.GetBondBetweenAtoms(i, s).GetBondTypeAsDouble() > 1 for s in subs)
        in_chair = i in chairs and not double
        if len(subs) == 1 and (view == "flat" or double or
                               not (len(nbrs) == 2 and _is_stereo(mol, i) and pl.fit is not None)):
            # one substituent: on the bisector; on a chair ring equatorial (flat view: the wedge shows its face)
            dirs = {subs[0]: _deg(chairs[i][1]) if in_chair and view != "flat" else mid}
        elif len(subs) > 2:
            continue  # not on a cage atom; left to RDKit
        elif in_chair:  # axial: the bond (in 3D) nearest the ring's normal; else equatorial
            slots = [_deg(chairs[i][0]), _deg(chairs[i][1])]
            if pl.fit is not None:
                r = np.array([xyz[k] for k in chairs[i][2]])
                normal = np.linalg.svd(r - r.mean(0))[2][2]
                ax = {t: abs(_unit3(np.array(xyz[t]) - np.array(xyz[i])) @ normal) for t in subs}
                order = sorted(subs, key=lambda t: -ax[t])
                if len(subs) == 1 and ax[subs[0]] < 0.5:  # cos 60°: nearer the ring plane than the normal
                    order = [None] + order
                dirs = {t: d for t, d in zip(order, slots) if t is not None}
            else:
                dirs = dict(zip(subs, slots[::-1]))
        else:  # two slots geminal_deg apart; exo / endo: the slot leaning to the bridge the bond leans to in 3D
            slots = [mid + half, mid - half]
            if pl.fit is not None:
                x, y = [b for b in c.bridges if i not in b]
                p3 = {t: np.array(xyz[t]) for t in subs}
                if len(subs) == 1:  # the H: opposite the sum of the other three bonds
                    o = np.array(xyz[i])
                    u = sum(_unit3(np.array(xyz[n.GetIdx()]) - o) for n in mol.GetAtomWithIdx(i).GetNeighbors())
                    p3[None] = o - _unit3(u) * 1.1

                def lean3(q):
                    return (np.mean([np.linalg.norm(q - np.array(xyz[k])) for k in x])
                            - np.mean([np.linalg.norm(q - np.array(xyz[k])) for k in y]))

                def lean2(d):
                    u = screen_dir(d)
                    q = (pl.pts[i][0] + u[0] * bond_length, pl.pts[i][1] + u[1] * bond_length)
                    return (np.mean([math.dist(q, pl.pts[k]) for k in x]) - np.mean([math.dist(q, pl.pts[k]) for k in y]))
                order = sorted(p3, key=lambda t: lean3(p3[t]))
                dirs = {t: d for t, d in zip(order, sorted(slots, key=lean2)) if t is not None}
                if len(subs) == 1:  # alone: on the bisector when its bond projects nearer there than to its slot
                    v = (p3[subs[0]] - np.array(xyz[i])) @ pl.fit
                    a = math.degrees(math.atan2(v[1], v[0]))
                    if _deg_diff(a, mid) < _deg_diff(a, dirs[subs[0]]):
                        dirs[subs[0]] = mid
            else:
                dirs = dict(zip(subs, slots))
        for s, d in dirs.items():
            u = screen_dir(d)
            pl.pts[s] = (pl.pts[i][0] + u[0] * bond_length, pl.pts[i][1] + u[1] * bond_length)


def _unit3(v):
    import numpy as np
    return v / np.linalg.norm(v)


def _ring_neighbors(mol, cage: set[int], i: int) -> list[int]:
    return [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in cage]


# --------------------------------------------------------------------------- choice


def _score(m: Chem.Mol, cage: set[int]) -> tuple[float, int]:
    """(crowding, crossings) as chair._score, in bond lengths, without the template's own
    overlaps: cage atom pairs, a cage label on a cage bond (quinuclidine's N over its rear bond,
    cut in the drawing) and crossings of two cage bonds."""
    conf = m.GetConformer()
    pts = [(conf.GetAtomPosition(i).x / 1.5, conf.GetAtomPosition(i).y / 1.5) for i in range(m.GetNumAtoms())]
    labeled = [a.GetSymbol() != "C" or a.HasProp("atomLabel") for a in m.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
    near = {frozenset(b) for b in bonds}
    crowd = 0.0
    for i, j in itertools.combinations(range(len(pts)), 2):
        if frozenset((i, j)) in near or (i in cage and j in cage):
            continue
        lim = CROWDED_LABELED_PER_BOND if labeled[i] or labeled[j] else CROWDED_PER_BOND
        crowd += max(0.0, lim - math.dist(pts[i], pts[j]))
    for i in range(len(pts)):
        if labeled[i]:
            for a, b in bonds:
                if i not in (a, b) and not (i in cage and a in cage and b in cage):
                    crowd += max(0.0, CROWDED_PER_BOND - seg_point_dist(pts[i], pts[a], pts[b]))
    cross = sum(1 for (a, b), (c, d) in itertools.combinations(bonds, 2)
                if not {a, b} & {c, d} and not {a, b, c, d} <= cage
                and segments_cross(pts[a], pts[b], pts[c], pts[d]))
    return round(crowd, 6), cross


def layout(mol: Chem.Mol, params: Bicyclic, bond_length: float, view: str = "perspective",
           flip_h: bool = False, want: dict[int, int] | None = None,
           want_mirror: bool | None = None, chair=None) -> tuple[Chem.Mol, dict[int, float], Cage] | None:
    """mol laid out on its cage's template (1.5 A per bond length, y up), atom depths and the cage
    (with `placed` and `mirror` set); None when it has no templated cage. ValueError for a view the
    cage has no template for. `want` (atom idx -> template vertex) and `want_mirror`: a species
    this one is drawn from (a reactant), whose placement it keeps where its stereo allows."""
    c = find(mol)
    if c is None:
        return None
    if c.fused:  # a ring fused on the cage: the flat view, the ring on a hexagon edge (user, 2026-12-18, M5 r7)
        view = "flat"
        if params.template(c.lengths, view) is None:
            return None
    t = params.template(c.lengths, view)
    if t is None:
        if view == "flat" and params.template(c.lengths, "perspective") is not None:
            raise ValueError(f"bicyclic: flat: a {c.name()} cage has no flat view (only [2.2.1] and [2.2.2] do); "
                             "use bicyclic: perspective")
        return None
    if view == "flat":  # the shortest bridge sits inside the hexagon: no room for its substituents
        crowded = [i for i in c.bridges[2] if _substituents(mol, set(c.atoms), i)]
        if crowded:
            raise ValueError(f"bicyclic: flat: the {c.name()} cage's one- or two-atom bridge (drawn inside the "
                             "hexagon) carries substituents, which the flat view has no room for; use "
                             "bicyclic: perspective")
    xyz = embed(mol)
    cands = placements(mol, c, t, params, bond_length, xyz, view, chair)
    if not cands:  # the 3D fit disagrees with every placement (should not happen): drop the stereo check
        cands = placements(mol, c, t, params, bond_length, None, view, chair)
    if c.fused:
        cands = [pl for pl in cands if _place_fused(c, pl, bond_length)]
        if not cands:
            return None
    cage = set(c.atoms)
    front_heads = {v for f in t.front for v in f if v in (0, 1)}
    hetero = [i for i in c.heads if mol.GetAtomWithIdx(i).GetSymbol() != "C"]
    scored = []
    for n, pl in enumerate(cands):
        pinned = Placement(list(pl.order), pl.mirror, 0, 1, pts=pl.pts)
        pref = sum(1 for i in hetero if pl.order.index(i) not in front_heads) if front_heads else 0
        for k, extra in enumerate(second_shell(mol, pinned, bond_length)):
            m = pinned_pt_layout(mol, {**pl.pts, **extra}, bond_length)
            crowd, cross = _score(m, cage)
            front = -sum(pl.depth.get(s, 0.0) for i in cage for s in _substituents(mol, cage, i)
                         if mol.GetAtomWithIdx(s).GetAtomicNum() > 1)
            kept = sum(1 for i, v in (want or {}).items() if i in pl.order and pl.order.index(i) != v) + \
                (want_mirror is not None and pl.mirror != want_mirror)
            kept = kept if crowd < KEEP_CROWD else len(pl.order) + 1  # too crowded to keep: as unmatched
            scored.append(((cross, kept, round(crowd, 1), pref, round(front, 3), crowd, pl.mirror != flip_h),
                           n, k, pl, m))
    _, _, _, pl, m = min(scored, key=lambda s: s[:3])
    if view == "flat":
        for v0, v1 in t.wedges:
            b = m.GetBondBetweenAtoms(pl.order[v0], pl.order[v1])
            b.SetIntProp(CAGE_WEDGE, pl.order[v0])
    c.placed, c.mirror, c.view = list(pl.order), pl.mirror, view
    for k, i in enumerate(pl.order[:2]):  # a bridgehead N's lone pair points where a substituent would: out along the axis
        p, q = pl.pts[i], pl.pts[pl.order[1 - k]]
        m.GetAtomWithIdx(i).SetDoubleProp(PAIR_DIR, math.degrees(math.atan2(q[1] - p[1], p[0] - q[0])))
    return m, _depths(mol, pl, cage, t), c


def _place_fused(c: Cage, pl: CagePlacement, bond_length: float) -> bool:
    """Each fused ring as a regular polygon on its hexagon edge, away from the hexagon's center
    (the bridgeheads' midpoint); False when a fused ring's edge is the bridge inside the hexagon
    ([2.2.2]'s third bridge)."""
    inner = 2 + len(c.bridges[0]) + len(c.bridges[1])  # vertices from here on: the bridge inside the hexagon
    a, b = pl.pts[pl.order[0]], pl.pts[pl.order[1]]
    center = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
    for ring in c.fused:
        if any(pl.order.index(i) >= inner for i in ring[:2]):
            return False
        p, q = pl.pts[ring[0]], pl.pts[ring[1]]
        n = len(ring)
        mid = ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2)
        out = unit((mid[0] - center[0], mid[1] - center[1]))
        apothem = bond_length / (2 * math.tan(math.pi / n))
        o = (mid[0] + out[0] * apothem, mid[1] + out[1] * apothem)
        r = bond_length / (2 * math.sin(math.pi / n))
        a0 = math.atan2(q[1] - o[1], q[0] - o[0])
        step = 2 * math.pi / n
        # walk from q away from p: the sign that puts vertex 1 (p) one step back from q
        back = math.atan2(p[1] - o[1], p[0] - o[0])
        sign = 1 if abs(math.remainder(a0 - step - back, 2 * math.pi)) < 1e-6 else -1
        for k, atom in enumerate(ring[2:], 1):
            ang = a0 + sign * k * step
            pl.pts[atom] = (o[0] + r * math.cos(ang), o[1] + r * math.sin(ang))
    return True


def _depths(mol: Chem.Mol, pl: CagePlacement, cage: set[int], t: BicyclicTemplate) -> dict[int, float]:
    """Cage atoms and their substituents: the fitted depth (none fitted: the template's front bond
    ends 1, the rest 0); atoms further out: the depth of the atom they hang off."""
    if pl.depth:
        z = {i: pl.depth[i] for i in cage}
        for i in cage:
            for s in _substituents(mol, cage, i):
                z[s] = pl.depth[s]
    else:
        front = {pl.order[v] for f in t.front for v in f}
        z = {i: 1.0 if i in front else 0.0 for i in cage}
    todo = list(z)
    while todo:
        i = todo.pop()
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j not in z:
                z[j] = z[i]
                todo.append(j)
    return z


def flat_atoms(mol: Chem.Mol, c: Cage, view: str) -> list[int]:
    """Atoms no RDKit wedge starts at: the whole cage in perspective (the drawing shows its
    stereo), the bridgeheads in the flat view (their bridge is the template's)."""
    return c.atoms if view == "perspective" else c.heads
