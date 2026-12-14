"""Haptic complexes and aromatic circles (style-spec.md §21; haptic_x1.0, aromatic_x1.0).

A haptic group binds a metal to several atoms of one ligand at once: η² (a bonded pair: an alkene),
η³ (a chain of three: an allyl), η⁵ / η⁶ (a whole five- or six-membered ring: Cp, an arene). The
ligand is its own fragment of the SMILES (`.`); the metal–ligand bond is drawn, never stored as a
bond, so RDKit checks the ligand and the metal's own fragment as written (the bookkeeping is the
user's: Cp written as the radical [CH]1C=CC=C1 or the anion, the metal's charge as it should show).

Drawing (style-spec.md §21; the reference positions were placed by hand, so they are centered here):
- η²: the C=C as drawn, its second line on the side away from the metal; a line from the C=C's
  midpoint, square to it, to the metal at `haptic.eta2_distance` x the bond length.
- η³: the allyl's bonds single; a 90° arc (`haptic.arc_*`) on the metal side, centered on the central
  atom; a line from the arc's apex to the metal, the metal a bond length from the apex.
- η⁵ / η⁶: the ring in perspective, straight above or below its metal (flattened by
  `haptic.foreshortening`; the front bonds bold, with wedges widening to them), an ellipse inside, a
  line from the ring's center to the metal at `haptic.ring_distance` x the bond length. An odd ring
  points a vertex at the metal; an even ring has flat front and back edges.
- Every η line starts `haptic.gap_per_margin` x margin_width from what it leaves (the C=C's line, the
  arc; the user, 2026-12-11: as the η² line in haptic_x1.0) and is clipped at the metal's label; an η⁵ /
  η⁶ line starts at the ring's center and is cut where the ring is in front of it, or cuts the ring
  where it is in front (the user, 2026-12-11: ChemDraw draws neither).
- The bound atoms' charges and radicals are not drawn (their electrons are in the η bond).

`aromatic_circles`: every aromatic ring (RDKit's aromaticity of the SMILES) drawn with single bonds
and a circle of `haptic.circle_per_inradius` x its inradius at its center.
"""

from __future__ import annotations

import math
import statistics
from dataclasses import dataclass, field

from rdkit import Chem

from .geometry import Point, add, dot, mul, perp, rotate, sub, unit

HAPTIC_GROUP = "_hapticGroup"  # atom: the index of its haptic group (a bound ligand atom)
HAPTIC_ORDER = "_hapticOrder"  # atom: its place in the group (ring or chain order)
HAPTIC_METAL = "_hapticMetal"  # atom: "k,k'" the groups bound to this metal
HAPTIC_STEREO = "_hapticStereo"  # bond: "wedge:i" | "hash:i", a piano-stool leg's mark, narrow at atom i (the metal)
# A half-sandwich's other ligands (a piano stool), degrees counter-clockwise on screen from +x with the ring straight
# up (haptic_x1.0: CpML3 and (η6-C6H6)M(CO)3 both 210, 315 wedged, 345 hashed). Other counts: spread evenly under the
# metal (unmeasured).
CROWD = 1.2  # η² placement: a ligand atom nearer than this x the bond length to the metal's side crowds it (a choice)
PIANO_STOOL = {3: ((210.0, None), (315.0, "wedge"), (345.0, "hash"))}  # haptic_x1.0's half-sandwiches
# ... when a leg carries a label (not a bare carbon): the wedge turned to 300°, so the labels at its end and
# the hash's clear each other (measured 315° crowds L / CO; the user, 2026-12-11). A hand-placed default
PIANO_STOOL_LABELED = {3: ((210.0, None), (300.0, "wedge"), (345.0, "hash"))}
AROMATIC = "_aromCircle"  # bond: in an aromatic ring of the SMILES (aromatic_circles)
STANDARD_BOND = 1.5  # chem.STANDARD_BOND (layout units)
SNAP = 1e-6


@dataclass
class HapticGroup:
    """One η group of a drawn Molecule (atom indices)."""
    metal: int
    atoms: list[int]  # ring or chain order; an η³'s central atom in the middle
    kind: str  # "eta2" | "eta3" | "ring"
    side: str = ""  # ring: "above" | "below" its metal on the page

    @property
    def eta(self) -> int:
        return len(self.atoms)


@dataclass
class Circles:
    """The rings drawn with a circle (aromatic_circles; atom indices in ring order)."""
    rings: list[list[int]] = field(default_factory=list)


# --------------------------------------------------------------------------- parsing


def _name(a: Chem.Atom) -> str:
    return f"{a.GetSymbol()}:{a.GetAtomMapNum()}" if a.GetAtomMapNum() else f"{a.GetSymbol()} (atom {a.GetIdx() + 1})"


def _chain(mol: Chem.Mol, idx: list[int]) -> list[int] | None:
    """The atoms in bond order (a path or, when closed, a ring), or None when they aren't one."""
    s = set(idx)
    adj = {i: [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in s] for i in idx}
    if any(len(v) > 2 for v in adj.values()):
        return None
    ends = [i for i, v in adj.items() if len(v) == 1]
    start = ends[0] if ends else idx[0]
    out, prev = [start], None
    while len(out) < len(idx):
        nxt = [j for j in adj[out[-1]] if j != prev and j not in out]
        if not nxt:
            return None
        prev = out[-1]
        out.append(nxt[0])
    return out


def mark(mol: Chem.Mol, groups) -> None:
    """Check the spec's haptic groups (spec.Haptic: metal and atom maps) on the parsed mol and set
    HAPTIC_GROUP / HAPTIC_ORDER on the bound atoms and HAPTIC_METAL on the metals."""
    from .chem import is_metal
    by_map = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    frag = {}
    for k, f in enumerate(Chem.GetMolFrags(mol)):
        for i in f:
            frag[i] = k
    metals: dict[int, list[int]] = {}
    used_frags: dict[int, int] = {}
    ring_sizes: dict[int, int] = {}
    for g, h in enumerate(groups):
        where = f"haptic {g + 1} (metal {h.metal})"
        for m in [h.metal, *h.atoms] + ([h.ring] if h.ring is not None else []):
            if m not in by_map:
                raise ValueError(f"{where}: no atom has map number {m}")
        mi = by_map[h.metal]
        ma = mol.GetAtomWithIdx(mi)
        if not is_metal(ma.GetAtomicNum()):
            raise ValueError(f"{where}: atom {_name(ma)} is not a metal")
        if h.ring is not None:
            rs = [r for r in mol.GetRingInfo().AtomRings() if by_map[h.ring] in r and len(r) in (5, 6)]
            if not rs:
                raise ValueError(f"{where}: atom {h.ring} is not in a five- or six-membered ring")
            if len(rs) > 1:
                raise ValueError(f"{where}: atom {h.ring} is in more than one ring; list the bound atoms (atoms: [...])")
            idx = list(rs[0])
        else:
            idx = [by_map[m] for m in h.atoms]
        order = _chain(mol, idx)
        ring = order is not None and len(order) > 2 and mol.GetBondBetweenAtoms(order[0], order[-1]) is not None
        n = len(idx)
        if n not in (2, 3, 5, 6):
            raise ValueError(f"{where}: η{n} is not drawn (2, 3, 5 or 6 atoms)")
        if order is None or (n in (5, 6) and not ring) or (n in (2, 3) and ring and n == 3):
            what = {2: "two bonded atoms (a C=C)", 3: "a chain of three atoms (an allyl)",
                    5: "a whole five-membered ring", 6: "a whole six-membered ring"}[n]
            raise ValueError(f"{where}: atoms {h.atoms} must be {what}")
        if n in (5, 6):
            ri = mol.GetRingInfo()
            if not any(set(r) == set(idx) for r in ri.AtomRings()):
                raise ValueError(f"{where}: atoms {h.atoms} must be a whole {n}-membered ring")
        fr = {frag[i] for i in idx}
        if len(fr) != 1:
            raise ValueError(f"{where}: atoms {h.atoms} are in different fragments")
        (f,) = fr
        if f == frag[mi]:
            raise ValueError(f"{where}: the ligand is bonded to the metal in the SMILES; write it as its own "
                             f"fragment (\".\"), the η bond is drawn from `haptic`")
        if f in used_frags:
            raise ValueError(f"{where}: its ligand fragment already binds through haptic {used_frags[f] + 1}; "
                             "one haptic group per ligand")
        used_frags[f] = g
        for k, i in enumerate(order):
            a = mol.GetAtomWithIdx(i)
            a.SetIntProp(HAPTIC_GROUP, g)
            a.SetIntProp(HAPTIC_ORDER, k)
        metals.setdefault(mi, []).append(g)
        ring_sizes[g] = len(idx)
    for mi, gs in metals.items():
        mol.GetAtomWithIdx(mi).SetProp(HAPTIC_METAL, ",".join(map(str, gs)))
        if sum(ring_sizes[g] >= 5 for g in gs) > 2:
            raise ValueError(f"metal {mol.GetAtomWithIdx(mi).GetAtomMapNum()}: more than two η⁵ / η⁶ rings")


def mark_aromatic(mol: Chem.Mol) -> None:
    """Set AROMATIC on the bonds RDKit finds aromatic in the (kekulized) parsed mol."""
    m = Chem.Mol(mol)
    Chem.SetAromaticity(m)
    for b in m.GetBonds():
        if b.GetIsAromatic():
            mol.GetBondWithIdx(b.GetIdx()).SetBoolProp(AROMATIC, True)


def is_haptic(mol: Chem.Mol) -> bool:
    return any(a.HasProp(HAPTIC_METAL) for a in mol.GetAtoms())


def groups_of(mol: Chem.Mol) -> list[tuple[int, list[int]]]:
    """(metal idx, bound atom idx in order) per group, by group index."""
    by_group: dict[int, list[tuple[int, int]]] = {}
    for a in mol.GetAtoms():
        if a.HasProp(HAPTIC_GROUP):
            by_group.setdefault(a.GetIntProp(HAPTIC_GROUP), []).append((a.GetIntProp(HAPTIC_ORDER), a.GetIdx()))
    metal_of = {}
    for a in mol.GetAtoms():
        if a.HasProp(HAPTIC_METAL):
            for g in a.GetProp(HAPTIC_METAL).split(","):
                metal_of[int(g)] = a.GetIdx()
    return [(metal_of[g], [i for _, i in sorted(by_group[g])]) for g in sorted(by_group)]


def kind_of(atoms: list[int]) -> str:
    return {2: "eta2", 3: "eta3"}.get(len(atoms), "ring")


# --------------------------------------------------------------------------- layout (layout units, y down)


def _frags(mol: Chem.Mol) -> list[set[int]]:
    return [set(f) for f in Chem.GetMolFrags(mol)]


def _regular(n: int, side: str, f: float, L: float, center: Point) -> tuple[list[Point], list[float]]:
    """Page points and depths (front positive) of a regular n-gon of side L lying flat, seen from above
    and in front: x as in the plane, y (depth) x f. An odd ring points a vertex at the metal (below the
    ring when side is above); an even ring has vertices left and right (flat front and back edges)."""
    R = L / (2 * math.sin(math.pi / n))
    if n % 2:
        start = 90.0 if side == "above" else -90.0  # degrees; +90: the front (down on the page)
    else:
        start = 0.0
    pts, depth = [], []
    for k in range(n):
        t = math.radians(start + 360.0 * k / n)
        pts.append((center[0] + R * math.cos(t), center[1] + f * R * math.sin(t)))
        depth.append(R * math.sin(t))
    return pts, depth


def _rigid(pts: list[Point], a: Point, b: Point, a2: Point, b2: Point, mirror: bool = False) -> list[Point]:
    """pts moved so a -> a2 and the direction a->b -> a2->b2 (mirrored across a->b first, if asked)."""
    u = unit(sub(b, a))
    out = []
    u2 = unit(sub(b2, a2))
    for p in pts:
        d = sub(p, a)
        x, y = dot(d, u), dot(d, perp(u))
        if mirror:
            y = -y
        out.append(add(a2, add(mul(u2, x), mul(perp(u2), y))))
    return out


def layout(mol: Chem.Mol, rotate_deg, flip_h: bool, flip_v: bool, preset_haptic,
           chicken_foot: bool = True) -> dict[int, float]:
    """Lay out a haptic complex in place (chem layout units, 1.5 per bond): the metals and their other
    ligands by RDKit with a stand-in atom bonded to the metal for each η group, then each ligand placed
    on its stand-in's direction (module docstring). Returns the depth (Atom.z) of every perspective ring
    atom and its substituents. Raises ValueError when the rings can't be drawn in perspective."""
    from . import chem
    hp = preset_haptic
    L = STANDARD_BOND
    groups = groups_of(mol)
    frags = _frags(mol)
    frag_of = {i: k for k, f in enumerate(frags) for i in f}
    core = Chem.RWMol(mol)
    stand = []
    for metal, atoms in groups:
        d = core.AddAtom(Chem.Atom(0))
        core.AddBond(metal, d, Chem.BondType.SINGLE)
        stand.append(d)
    core = core.GetMol()
    core.UpdatePropertyCache(strict=False)
    chem.layout_2d(core, chicken_foot)
    rings = [k for k, (_, atoms) in enumerate(groups) if len(atoms) >= 5]
    pts = chem.coords(core)
    real = [math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in core.GetBonds()
            if b.GetBeginAtomIdx() not in stand and b.GetEndAtomIdx() not in stand]
    every = real or [math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in core.GetBonds()]
    k_len = L / statistics.median(every)  # bonds exactly L, as the drawing's scale assumes
    pts = [mul(p, k_len) for p in pts]
    if rings and rotate_deg not in (None, "auto") and float(rotate_deg) % 360:
        raise ValueError("an η⁵ / η⁶ ring is drawn in perspective, straight above or below its metal: "
                         "orientation.rotate can't be set (flip_v puts the ring below the metal)")
    first = rings[0] if rings else 0  # its ligand straight above its metal (haptic_x1.0), then the spec's turn
    m0 = groups[first][0]
    d0 = sub(pts[stand[first]], pts[m0])
    turn = math.degrees(math.atan2(-d0[1], d0[0])) - 90.0
    pts = [rotate(p, -turn) for p in pts]
    stereo = _piano_stools(core, groups, stand, pts, (preset_haptic.leg_length - 1.0) * L)
    if not rings and rotate_deg not in (None, "auto"):
        pts = [rotate(p, float(rotate_deg)) for p in pts]
    if flip_h:
        pts = [(-x, y) for x, y in pts]
    if flip_v:
        pts = [(x, -y) for x, y in pts]
    for k in rings[1:]:
        m, _ = groups[k]
        d = unit(sub(pts[stand[k]], pts[m]))
        if abs(d[0]) > 0.05:
            if any(groups[j][0] == m for j in rings if j != k):
                raise ValueError("two η⁵ / η⁶ rings on one metal are drawn above and below it (a sandwich); "
                                 "a bent metallocene is not drawn yet")
            raise ValueError("every η⁵ / η⁶ ring is drawn straight above or below its metal; the metals' "
                             "other ligands put one of them at a slant")
    for (metal, nb), kind in stereo.items():
        mol.GetBondBetweenAtoms(metal, nb).SetProp(HAPTIC_STEREO, f"{kind}:{metal}")
    depth: dict[int, float] = {}
    out = list(pts[:mol.GetNumAtoms()])
    for k, (metal, atoms) in enumerate(groups):
        P = pts[metal]
        d = unit(sub(pts[stand[k]], P))
        lig = sorted(frags[frag_of[atoms[0]]])
        if len(atoms) >= 5:
            side = "above" if d[1] < 0 else "below"
            C = add(P, mul(d, hp.ring_distance * L))
            ring_pts, ring_z = _regular(len(atoms), side, hp.foreshortening, L, C)
            shift = _ring_shift(mol, atoms, max(range(len(atoms)), key=lambda v: ring_pts[v][0]))
            for j, i in enumerate(atoms):
                v = (j + shift) % len(atoms)
                out[i] = ring_pts[v]
                depth[i] = ring_z[v]
            _place_branches(mol, atoms, lig, pts, out, depth, C, L)
        elif len(atoms) == 2:
            a, b = atoms
            M = add(P, mul(d, hp.eta2_distance * L))
            lig_set = set(lig)
            others = [i for i in lig if i not in atoms]
            best = None
            mid = mul(add(pts[a], pts[b]), 0.5)
            near = [pts[i] for i in range(mol.GetNumAtoms()) if i not in lig_set]
            for sgn in (1, -1):
                for mirror in (False, True):
                    new = _rigid([pts[i] for i in lig], mid, pts[b], M, add(M, mul(perp(d), sgn)), mirror)
                    pos = dict(zip(lig, new))
                    away = sum(dot(sub(pos[i], M), d) for i in others)
                    crowd = sum(1 for i in others for q in near if math.dist(pos[i], q) < CROWD * L)
                    key = (-crowd, round(away, 6), not mirror, sgn)
                    if best is None or key > best[0]:
                        best = (key, pos)
            for i, p in best[1].items():
                out[i] = p
        else:  # η³: the central atom on the metal's line, the termini toward the metal
            a, c, e = atoms
            Bp = add(P, mul(d, (1.0 + hp.arc_apex) * L))
            mid_ae = mul(add(pts[a], pts[e]), 0.5)
            new = _rigid([pts[i] for i in lig], pts[c], mid_ae, Bp, P)
            for i, p in zip(lig, new):
                out[i] = p
    mol.RemoveAllConformers()
    mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()), assignId=True)
    chem.set_coords(mol, out)
    return depth


def _piano_stools(core: Chem.Mol, groups, stand: list[int], pts: list[Point], stretch: float = 0.0
                  ) -> dict[tuple[int, int], str]:
    """Turn the other ligands (with their branches) of each metal with one η group to fixed directions
    under it (the group straight up), in place: a half-sandwich's three legs PIANO_STOOL's (PIANO_STOOL_LABELED
    when a leg carries a label), any other count
    spread evenly over the lower half (unmeasured: 225° and 315° for two). Returns the legs' marks
    {(metal, neighbor): "wedge" | "hash"}. Each leg, with its branch, moves `stretch` farther out along the
    leg (haptic.leg_length)."""
    marks = {}
    stands = set(stand)
    for metal, atoms in groups:
        if sum(m == metal for m, _ in groups) != 1:
            continue
        nbs = [n.GetIdx() for n in core.GetAtomWithIdx(metal).GetNeighbors() if n.GetIdx() not in stands]
        if not nbs:
            continue
        k = len(nbs)
        labeled = any(core.GetAtomWithIdx(j).GetAtomicNum() != 6 for j in nbs)
        stool = PIANO_STOOL_LABELED if labeled else PIANO_STOOL
        want = (stool.get(k) if len(atoms) >= 5 else None) or \
            tuple((180.0 + (i + 1) * 180.0 / (k + 1), None) for i in range(k))
        P = pts[metal]
        nbs.sort(key=lambda j: (math.degrees(math.atan2(-(pts[j][1] - P[1]), pts[j][0] - P[0])) - 90.0) % 360.0)
        for j, (ang, mark) in zip(nbs, want):
            cur = math.degrees(math.atan2(-(pts[j][1] - P[1]), pts[j][0] - P[0]))
            out = (math.cos(math.radians(ang)) * stretch, -math.sin(math.radians(ang)) * stretch)
            for x in _branch(core, j, metal)[1:]:
                pts[x] = add(rotate(pts[x], ang - cur, P), out)
            if mark:
                marks[(metal, j)] = mark
    return marks


def _ring_shift(mol: Chem.Mol, atoms: list[int], right: int) -> int:
    """How far round the polygon the group's atoms go: the first substituted ring atom on the right-hand
    vertex `right` (a substituent drawn whole, beside the ring), else the first atom on vertex 0."""
    ring = set(atoms)
    subs = [j for j, i in enumerate(atoms) if any(nb.GetIdx() not in ring for nb in mol.GetAtomWithIdx(i).GetNeighbors())]
    return (right - subs[0]) % len(atoms) if subs else 0


def _place_branches(mol: Chem.Mol, atoms: list[int], lig: list[int], pts, out, depth, C: Point, L: float) -> None:
    """Each substituent of a perspective ring: its first bond radial on the page from the ring's center,
    a bond length long, the branch carried rigidly from its flat layout; the branch takes its ring
    atom's depth."""
    ring = set(atoms)
    for i in atoms:
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            j = nb.GetIdx()
            if j in ring:
                continue
            branch = _branch(mol, j, i)
            if ring & set(branch[1:]):
                raise ValueError("a ring fused to an η⁵ / η⁶ ring (indenyl, fluorenyl) is not drawn yet")
            r = unit(sub(out[i], C))
            new = _rigid([pts[x] for x in branch], pts[i], pts[j], out[i], add(out[i], mul(r, L)))
            for x, p in zip(branch[1:], new[1:]):
                out[x] = p
                depth[x] = depth[i]


def _branch(mol: Chem.Mol, start: int, block: int) -> list[int]:
    """start and every atom reachable from it without passing through block."""
    seen, stack = {start}, [start]
    while stack:
        u = stack.pop()
        for nb in mol.GetAtomWithIdx(u).GetNeighbors():
            w = nb.GetIdx()
            if w != block and w not in seen:
                seen.add(w)
                stack.append(w)
    return [block] + sorted(seen)


# --------------------------------------------------------------------------- the drawn Molecule


def finish(rdmol: Chem.Mol, m) -> None:
    """The drawn Molecule's haptic groups, perspective bonds and circles (from the RDKit mol's props):
    the bonds of an η³ chain and of η⁵ / η⁶ and circled rings drawn single (Bond.delocalized keeps the
    CDXML's Order 1.5 for a ring), a ring's front bonds bold or wedged (Bond.persp), the bound atoms'
    charges and radicals hidden (display only)."""
    groups = groups_of(rdmol)
    for metal, atoms in groups:
        kind = kind_of(atoms)
        g = HapticGroup(metal, atoms, kind)
        if kind == "ring":
            g.side = "above" if m.atoms[atoms[0]].y < m.atoms[metal].y and \
                sum(m.atoms[i].y for i in atoms) / len(atoms) < m.atoms[metal].y else "below"
        m.haptic.append(g)
        for i in atoms:
            a = m.atoms[i]
            a.charge, a.radicals, a.haptic = 0, 0, True
        if kind in ("eta3", "ring"):
            chain = atoms + ([atoms[0]] if kind == "ring" else [])
            for x, y in zip(chain, chain[1:]):
                b = next(bd for bd in m.bonds if {bd.a, bd.b} == {x, y})
                b.order, b.stereo = 1, None
                b.delocalized = kind == "ring"
        if kind == "ring":
            _perspective_bonds(m, atoms)
    for rb in rdmol.GetBonds():
        if rb.HasProp(HAPTIC_STEREO):
            kind, narrow = rb.GetProp(HAPTIC_STEREO).split(":")
            b = m.bonds[rb.GetIdx()]
            b.a, b.b = int(narrow), b.other(int(narrow))
            b.stereo = kind
    arom = {b.GetIdx() for b in rdmol.GetBonds() if b.HasProp(AROMATIC)}
    if arom:
        haptic_rings = [set(g.atoms) for g in m.haptic if g.kind == "ring"]
        for ring in m.rings:
            cyc = list(zip(ring, ring[1:] + ring[:1]))
            bonds = [next(bd for bd in m.bonds if {bd.a, bd.b} == {x, y}) for x, y in cyc]
            if all(bd.idx in arom for bd in bonds) and set(ring) not in haptic_rings:
                m.circles.append(list(ring))
                for bd in bonds:
                    bd.order, bd.stereo, bd.delocalized = 1, None, True


def _perspective_bonds(m, atoms: list[int]) -> None:
    """A perspective ring's front bonds (haptic_x1.0): the front edge bold, the bonds that end on its
    ends wedged, wide there; with a front vertex instead (an odd ring above its metal), the two bonds
    meeting there wedged, wide at it. Bond.persp: "bold" | "wedge" (b.a narrow, b.b wide) | "plain"."""
    n = len(atoms)
    ys = [m.atoms[i].y for i in atoms]
    front = max(ys)
    at_front = [k for k in range(n) if abs(ys[k] - front) < 1e-3]
    edges = [(atoms[k], atoms[(k + 1) % n]) for k in range(n)]
    for x, y in edges:
        b = next(bd for bd in m.bonds if {bd.a, bd.b} == {x, y})
        b.persp = "plain"
    front_atoms = {atoms[k] for k in at_front}
    for x, y in edges:
        b = next(bd for bd in m.bonds if {bd.a, bd.b} == {x, y})
        if {x, y} <= front_atoms:
            b.persp = "bold"
        elif x in front_atoms or y in front_atoms:
            wide = x if x in front_atoms else y
            b.a, b.b = b.other(wide), wide
            b.persp = "wedge"
