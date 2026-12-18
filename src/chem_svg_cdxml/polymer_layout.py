"""A polymer's layout (style-spec.md §17; polymer_x1.0), on the RDKit mol polymer.assemble builds.

orient() lays the backbone out horizontally, head on the left, pendants below (polymer_x1.0); the
backbone runs on through the start and end groups along their longest chain (_backbone).
chain_layout() draws a species with chain ends (POLY_END) as a growing chain.

Several polymeric segments (style-spec.md §17.2, polymer_2_x1.0): a unit's repeats (POLY_REP) are nested on
its backbone or grafts off it (_graft_paths: hung from the stem as a zigzag across the backbone). A
crosslinked chain (POLY_CHAIN 1) is laid out on its own and put one link bond below the first (_crosslink_layout).
"""

from __future__ import annotations

import math

from rdkit import Chem

from . import chem
from .chem import POLY_CHAIN, POLY_END, POLY_REP, POLY_SEG  # atom props: segment; "dangling" / "wavy" chain end; repeat; chain
from .geometry import Point, sub
from .graph import merge_overlapping
from .polymer import branch, is_polymer, segs

CHAIN_STRETCH = 2.0  # chain_layout's stretched last bond: polymer.crossing_stretch (polymer_x1.0, 2.000; every preset)


def _junction(mol: Chem.Mol, seg: list[int], s: int) -> tuple[int, int]:
    """(atom in segment s, atom in segment s + 1) of the bond joining them."""
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if {seg[i], seg[j]} == {s, s + 1}:
            return (i, j) if seg[i] == s else (j, i)
    raise ValueError(f"polymer: no bond joins segment {s} to {s + 1}")


def _chainy(mol: Chem.Mol, i: int) -> bool:
    """An atom a drawn chain may run through: not H, not in a ring, not an abbreviation label."""
    a = mol.GetAtomWithIdx(i)
    return a.GetAtomicNum() != 1 and not mol.GetRingInfo().NumAtomRings(i) and not a.HasProp(chem.ABBREV_PROP)


def _longest(mol: Chem.Mol, u: int, prev: int, keep=lambda i: True) -> list[int]:
    """The longest path from u (reached from prev) through chainy atoms that `keep` allows (a
    tree): ties to the larger branch, then to one not leaving through a carbonyl carbon (an ester
    stays a pendant, as polymer_x1.0's PMMA)."""
    def rank(path):
        if len(path) == 1:
            return (1, -1, False)
        w = path[1]
        carbonyl = any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(mol.GetAtomWithIdx(w)).GetAtomicNum() == 8
                       for b in mol.GetAtomWithIdx(w).GetBonds())
        return (len(path), len(branch(mol, w, u)), not carbonyl)

    best = [u]
    for nb in mol.GetAtomWithIdx(u).GetNeighbors():
        w = nb.GetIdx()
        if w != prev and _chainy(mol, w) and keep(w):
            cand = [u] + _longest(mol, w, u, keep)
            if rank(cand) > rank(best):
                best = cand
    return best


def _backbone(mol: Chem.Mol) -> list[int]:
    """Atoms from the head-side chain end to the tail-side one: junction to junction, then on into
    the start and end groups along their longest chain (_longest), up to an sp atom, and short of a
    last terminal atom whose neighbor carries a ring (S-C(=S)-Ph: the ring continues the zigzag;
    style-spec.md §17)."""
    seg = segs(mol)
    n = max(seg)
    left, _ = _junction(mol, seg, 0)
    _, right = _junction(mol, seg, n - 1)
    path = list(Chem.GetShortestPath(mol, left, right))
    on = set(path)

    def into(end: int, side: int) -> list[int]:  # path[0] or path[-1] onward, excluding it
        if not _chainy(mol, end):
            return []
        ext = _longest(mol, end, -1, lambda w: seg[w] == side and w not in on)[1:]
        cut = next((k for k, i in enumerate(ext) if _linear(mol.GetAtomWithIdx(i))), len(ext))
        ext = ext[:cut]
        if ext and mol.GetAtomWithIdx(ext[-1]).GetDegree() == 1:
            # a terminal atom (C=S) beside a ring: the ring continues the zigzag instead (S-C(=S)-Ph)
            par = ext[-2] if len(ext) > 1 else end
            if any(seg[nb.GetIdx()] == side and mol.GetRingInfo().NumAtomRings(nb.GetIdx())
                   for nb in mol.GetAtomWithIdx(par).GetNeighbors()):
                ext = ext[:-1]
        return ext

    return into(left, 0)[::-1] + path + into(right, n)


def layout(mol: Chem.Mol) -> None:
    """2D coordinates: an acyclic backbone pinned to a horizontal zigzag at 120 deg (the phase that
    puts more pendant-bearing atoms on its lower vertices), the rest laid out by CoordGen round
    it; a backbone through a ring (poly(p-phenylene)) laid out freely. Then orient()."""
    from rdkit import Geometry

    if any(a.HasProp(POLY_CHAIN) for a in mol.GetAtoms()):
        _crosslink_layout(mol)
        return
    path = _backbone(mol)
    ring = mol.GetRingInfo()
    if any(ring.NumAtomRings(i) for i in path):
        if _graft_paths(mol, path):
            raise ValueError("polymer: a graft on a backbone through a ring isn't drawn (the graft hangs from a zigzag "
                             "backbone); draw the backbone without a ring, or the graft as its own polymer")
        chem.layout_2d(mol)
        orient(mol)
        return
    on = set(path)
    pend = [k for k, i in enumerate(path) if any(nb.GetIdx() not in on and nb.GetAtomicNum() != 1
                                                 for nb in mol.GetAtomWithIdx(i).GetNeighbors())]
    phase = 0 if sum(k % 2 == 0 for k in pend) >= sum(k % 2 == 1 for k in pend) else 1
    b = chem.STANDARD_BOND
    cmap = {i: Geometry.Point2D(k * b * math.cos(math.radians(30)), -b / 2 if (k + phase) % 2 == 0 else 0.0)
            for k, i in enumerate(path)}  # y up: the phase's vertices low
    m = chem.pinned_layout(chem.dative_as_single(mol), cmap)
    chem.take_conformer(mol, m)
    chem.chicken_feet(mol, fixed=frozenset(cmap))
    grafts = _graft_paths(mol, path)
    if not _tree_layout(mol, path, phase, grafts=grafts):
        if grafts:
            raise ValueError("polymer: the graft can't be drawn down from its backbone atom without meeting other "
                             "atoms (a stem atom takes the graft and at most one other pendant)")
        _upright_pairs(mol, path, phase)
    orient(mol, level=True)


def _graft_paths(mol: Chem.Mol, path: list[int]) -> list[list[int]]:
    """Each graft's chain (style-spec.md §17.2): from its backbone atom (the stem) through the repeat to its free
    end `*`, for every repeat not on the backbone `path`."""
    on = set(path)
    reps: dict[int, set[int]] = {}
    for a in mol.GetAtoms():
        if a.HasProp(POLY_REP):
            reps.setdefault(a.GetIntProp(POLY_REP), set()).add(a.GetIdx())
    out = []
    for r, atoms in sorted(reps.items()):
        if atoms & on:
            continue
        ends = [nb.GetIdx() for i in atoms for nb in mol.GetAtomWithIdx(i).GetNeighbors()
                if nb.GetIdx() not in atoms and (nb.HasProp(POLY_END) or nb.HasProp(chem.POLY_GEND))]
        if not ends:
            raise ValueError("polymer: a repeat off the backbone is a graft and needs a free end: a further '*' "
                             "bonded to the repeat, or an end group (`end:`)")
        # breadth first from the free end to the backbone
        prev, queue = {ends[0]: None}, [ends[0]]
        stem = None
        while queue and stem is None:
            u = queue.pop(0)
            for nb in mol.GetAtomWithIdx(u).GetNeighbors():
                w = nb.GetIdx()
                if w in prev:
                    continue
                prev[w] = u
                if w in on:
                    stem = w
                    break
                queue.append(w)
        g = [stem]
        while g[-1] != ends[0]:
            g.append(prev[g[-1]])
        out.append(g)
    return out


def _crosslink_layout(mol: Chem.Mol) -> None:
    """Two crosslinked chains (style-spec.md §17.2): each laid out on its own (layout), with a stand-in `*` on its
    link atom so the link counts as a pendant; the first turned so its link points down, the second so its link
    points up, the second placed with its link atom where the first's stand-in is (one bond below)."""
    chains = sorted({a.GetIntProp(POLY_CHAIN) if a.HasProp(POLY_CHAIN) else 0 for a in mol.GetAtoms()})
    if chains != [0, 1]:
        raise ValueError("polymer: a crosslink joins exactly two chains")
    cid = [a.GetIntProp(POLY_CHAIN) if a.HasProp(POLY_CHAIN) else 0 for a in mol.GetAtoms()]
    link = [b for b in mol.GetBonds() if cid[b.GetBeginAtomIdx()] != cid[b.GetEndAtomIdx()]]
    if len(link) != 1:
        raise ValueError("polymer: two crosslinked chains are joined by exactly one bond")
    a0, b0 = link[0].GetBeginAtomIdx(), link[0].GetEndAtomIdx()
    if cid[a0]:
        a0, b0 = b0, a0
    placed: dict[int, Point] = {}
    stand_in: dict[int, Point] = {}
    for c, mine in ((0, a0), (1, b0)):
        rw = Chem.RWMol(mol)
        for a in rw.GetAtoms():
            a.SetIntProp("_xlOrig", a.GetIdx())
        d = rw.AddAtom(Chem.Atom(0))
        rw.GetAtomWithIdx(d).SetIntProp(POLY_SEG, rw.GetAtomWithIdx(mine).GetIntProp(POLY_SEG))
        rw.GetAtomWithIdx(d).SetIntProp("_xlOrig", -1)
        rw.AddBond(mine, d, Chem.BondType.SINGLE)
        rw.RemoveBond(a0, b0)
        for i in sorted((i for i in range(mol.GetNumAtoms()) if cid[i] != c), reverse=True):
            rw.RemoveAtom(i)
        sub = rw.GetMol()
        for a in sub.GetAtoms():
            a.ClearProp(POLY_CHAIN)
        Chem.SanitizeMol(sub, chem.SANITIZE_OPS)
        layout(sub)
        pts = chem.coords(sub)  # y down
        orig = [a.GetIntProp("_xlOrig") for a in sub.GetAtoms()]
        me = orig.index(mine)
        dummy = orig.index(-1)
        down = pts[dummy][1] > pts[me][1]
        if down != (c == 0):  # the first chain's link points down, the second's up
            pts = [(x, -y) for x, y in pts]
        pts = _link_vertex(sub, pts, me, dummy, 1.0 if c == 0 else -1.0)
        if c == 1:  # the second chain's link atom on the first's stand-in
            dx, dy = stand_in[0][0] - pts[me][0], stand_in[0][1] - pts[me][1]
            pts = [(x + dx, y + dy) for x, y in pts]
        for k, i in enumerate(orig):
            if i >= 0:
                placed[i] = pts[k]
        stand_in[c] = pts[dummy]
    if not mol.GetNumConformers():
        mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()), assignId=True)
    chem.set_coords(mol, [placed[i] for i in range(mol.GetNumAtoms())])


def _link_vertex(mol: Chem.Mol, pts: list[Point], me: int, dummy: int, sign: float) -> list[Point]:
    """A link atom at the end of an acyclic branch made a vertex like the rest (user 2026-12-18, MBAm): the link
    bond is drawn straight down (sign 1, y down) or up (-1) from it, so the branch's end (the link atom, its other
    groups and the atom before it, P) is turned about it to put its stand-in there, its bonds at 120 deg kept; the
    atom before P (G) is then put between P and the atom before G (N1), one bond from each at 120 deg: the end is
    mirrored across the link bond if need be so it mirrors the branch's start (P on the side of the link atom that
    N1 is of its predecessor), and moved to put P straight along the link from N1, G beside them away from the link
    atom. The bonds either side of G are bent to fit (the two amides of MBAm alike). Unchanged when the link is
    already straight, the link atom is on the backbone or in a ring, the branch has fewer than four atoms before
    the link atom, or G or P is in a ring."""
    ring = mol.GetRingInfo()
    vx, vy = pts[dummy][0] - pts[me][0], pts[dummy][1] - pts[me][1]
    turn = math.atan2(sign, 0.0) - math.atan2(vy, vx)
    turn = (turn + math.pi) % (2 * math.pi) - math.pi
    if abs(turn) < math.radians(1) or ring.NumAtomRings(me):
        return pts
    on = set(_backbone(mol))
    if me in on:
        return pts
    near = min(on, key=lambda i: len(Chem.GetShortestPath(mol, me, i)))
    path = list(Chem.GetShortestPath(mol, near, me))  # backbone atom ... G, P, link atom
    if len(path) < 5:
        return pts
    n1, g, p = path[-4], path[-3], path[-2]
    if ring.NumAtomRings(g) or ring.NumAtomRings(p):
        return pts
    end = set(branch(mol, p, g))  # P, the link atom and everything beyond (the stand-in too)
    gside = set(branch(mol, g, p)) - set(branch(mol, n1, g))  # G and its own groups
    c, s_ = math.cos(turn), math.sin(turn)
    o = pts[me]
    b = chem.STANDARD_BOND
    want = math.sqrt(3) * b  # the two atoms either side of G 120 deg apart at G
    turned = {}
    for i in end:
        x, y = pts[i][0] - o[0], pts[i][1] - o[1]
        turned[i] = (c * x - s_ * y, s_ * x + c * y)
    # mirrored across the link bond if need be, so P is on the side of the link atom that the atom before G is of
    # its own predecessor: the end the mirror image of the branch's start (MBAm's NH right of each C=O)
    side = pts[n1][0] - pts[path[-5]][0]
    mirror = abs(side) > 1e-6 and (turned[p][0] > 0) != (side > 0)
    new = list(pts)
    for i in end:
        x, y = turned[i]
        new[i] = (o[0] + (-x if mirror else x), o[1] + y)
    # the end moved so P is `want` straight along the link from the atom before G
    tx, ty = pts[n1][0] - new[p][0], pts[n1][1] + sign * want - new[p][1]
    for i in end:
        new[i] = (new[i][0] + tx, new[i][1] + ty)
    a, q = new[n1], new[p]
    mx, my = (a[0] + q[0]) / 2, (a[1] + q[1]) / 2
    cx = new[me][0]  # G on the side away from the link atom (MBAm: away from both carbonyls)
    gx = mx + (0.5 * b if cx < mx else -0.5 * b)
    if abs(cx - mx) < 1e-6:
        gx = mx + (0.5 * b if pts[g][0] >= mx else -0.5 * b)
    dx, dy = gx - pts[g][0], my - pts[g][1]
    for i in gside:
        new[i] = (pts[i][0] + dx, pts[i][1] + dy)
    return new


def _linear(atom) -> bool:
    """An sp atom (a triple bond, or two double bonds): its bonds run straight through it."""
    kinds = [b.GetBondType() for b in atom.GetBonds()]
    return Chem.BondType.TRIPLE in kinds or kinds.count(Chem.BondType.DOUBLE) >= 2


def _ring_systems(mol: Chem.Mol) -> list[set[int]]:
    return merge_overlapping(set(r) for r in mol.GetRingInfo().AtomRings())


def _tree_layout(mol: Chem.Mol, path: list[int], phase: int, end_pendant: bool = False,
                 grafts: list[list[int]] = ()) -> bool:
    """Everything off the pinned backbone at 120 deg (style-spec.md §17): a backbone atom's one
    pendant points straight away from the chain; of two, the larger points away and the smaller
    straight the other way, between the backbone bonds at 60 deg to each (polymer_x1.0's PMMA).
    Off the chain, each branch zigzags (the larger branch continues the zigzag; at a carbonyl the
    chain heads toward the tail, as polymer_x1.0's esters), a fourth bond sits between the parent
    bond and the main one, sp atoms run straight, rings keep the depictor's shape, turned so the
    bond to them bisects their outside angle. A start or end group continues the backbone's
    zigzag (its two other groups an upright pair); with `end_pendant`, a last atom whose one other
    group is a ring or a label has it straight away from the chain instead, as a pendant (polymer_x1.0's
    ~~CH2-CH(Ph)•). Returns False (coordinates untouched) when the
    backbone has an sp atom inside, an atom has more than four bonds, or two atoms would clash.
    `grafts` (_graft_paths): each graft's chain from its stem down, pinned as a zigzag across the backbone, its
    first bond 30 deg off the stem's pendant direction toward the tail (polymer_2_x1.0's graft); its atoms'
    pendants by the backbone's rule turned with it. The stem's other pendant, if any, points the other way."""
    conf = mol.GetConformer()
    old = {i: (conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(mol.GetNumAtoms())}
    b = chem.STANDARD_BOND
    if any(_linear(mol.GetAtomWithIdx(i)) for i in path[1:-1]):
        return False
    pos = {i: old[i] for i in path}  # y up, the pinned zigzag
    systems = {i: s for s in _ring_systems(mol) for i in s}

    def ang(p, q):
        return math.degrees(math.atan2(q[1] - p[1], q[0] - p[0]))

    def at(p, a):
        return (p[0] + b * math.cos(math.radians(a)), p[1] + b * math.sin(math.radians(a)))

    def size(start, block):
        return len(branch(mol, start, block))

    def out_of_ring(r, sys):
        nbs = [n.GetIdx() for n in mol.GetAtomWithIdx(r).GetNeighbors() if n.GetIdx() in sys]
        pts = [pos[n] for n in nbs] if len(nbs) == 2 else [pos[n] for n in sys]
        cx, cy = sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts)
        return math.degrees(math.atan2(pos[r][1] - cy, pos[r][0] - cx))

    def place_ring(c, target, a_in):
        sys = systems[c]
        nbs = [n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() in sys]
        pts = [old[n] for n in nbs] if len(nbs) == 2 else [old[n] for n in sys]
        cx, cy = sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts)
        have = math.atan2(old[c][1] - cy, old[c][0] - cx)
        r = math.radians(a_in + 180) - have
        cr, sr = math.cos(r), math.sin(r)
        for x in sys:
            dx, dy = old[x][0] - old[c][0], old[x][1] - old[c][1]
            pos[x] = (target[0] + dx * cr - dy * sr, target[1] + dx * sr + dy * cr)
        for x in sys:
            for nb in mol.GetAtomWithIdx(x).GetNeighbors():
                if nb.GetIdx() not in pos:
                    grow(x, [nb.GetIdx()], out_of_ring(x, sys), 0)

    def grow(u, kids, a_in, turn):
        """Place kids of u (u placed, reached along a_in), main branch first."""
        if not kids:
            return
        if _linear(mol.GetAtomWithIdx(u)) and len(kids) == 1:
            rel = [0]
        else:
            if len(kids) > 3:
                raise _Clash
            kids = sorted(kids, key=lambda k: -size(k, u))
            t = -turn
            if not t:  # toward the tail (+x) if that is a side; else counterclockwise
                t = 1 if math.cos(math.radians(a_in + 60)) >= math.cos(math.radians(a_in - 60)) - 1e-9 else -1
            rel = [60 * t, -60 * t, 120 * t][:len(kids)]
        for k, r in zip(kids, rel):
            a = a_in + r
            p = at(pos[u], a)
            if k in systems:
                place_ring(k, p, a)
                continue
            pos[k] = p
            nxt = [n.GetIdx() for n in mol.GetAtomWithIdx(k).GetNeighbors() if n.GetIdx() not in pos]
            grow(k, nxt, a, (r > 0) - (r < 0))

    def free(i):
        return [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in pos]

    def outward(chain, k):  # a zigzag vertex's pendant direction: away from its neighbors' midpoint
        p, q = pos[chain[k - 1]], pos[chain[k + 1]]
        return ang(((p[0] + q[0]) / 2, (p[1] + q[1]) / 2), pos[chain[k]])

    stems = set()
    try:
        last = len(path) - 1
        for g in grafts:
            k = path.index(g[0])
            if not 0 < k < last or g[0] in stems:
                raise _Clash
            stems.add(g[0])
            out = 90.0 if outward(path, k) > 0 else -90.0  # straight up or down
            turn = 30.0 if out < 0 else -30.0  # its first bond toward the tail (+x)
            for j in range(1, len(g)):
                if g[j] in pos:
                    raise _Clash
                pos[g[j]] = at(pos[g[j - 1]], out + (turn if j % 2 else -turn))
            if free(g[-1]):  # an end group beyond its first atom (PolymerRepeat.end): continue the zigzag
                a_in = ang(pos[g[-2]], pos[g[-1]])
                grow(g[-1], free(g[-1]), a_in, 1 if (len(g) - 1) % 2 else -1)
            for j in range(1, len(g) - 1):
                nbs = sorted(free(g[j]), key=lambda x: -size(x, g[j]))
                if len(nbs) > 2:
                    raise _Clash
                a_out = outward(g, j)
                for x, a in zip(nbs, (a_out, a_out + 180)):
                    p = at(pos[g[j]], a)
                    if x in systems:
                        place_ring(x, p, a)
                    else:
                        pos[x] = p
                        grow(x, free(x), a, 0)
        for k, i in enumerate(path):
            nbs = free(i)
            if not nbs:
                continue
            if 0 < k < last:
                # the zigzag is horizontal: a low vertex's pendants point straight down (even beside a
                # stretched bond, whose rise is kept), a high one's straight up
                low = pos[i][1] < (pos[path[k - 1]][1] + pos[path[k + 1]][1]) / 2
                inward = 90.0 if low else -90.0
                if len(nbs) > 2 or (i in stems and len(nbs) > 1):
                    raise _Clash
                nbs = sorted(nbs, key=lambda j: -size(j, i))
                for j, a in zip(nbs, (inward,) if i in stems else (inward + 180, inward)):
                    p = at(pos[i], a)
                    if j in systems:
                        place_ring(j, p, a)
                    else:
                        pos[j] = p
                        grow(j, free(j), a, 0)
            else:  # a start or end group: continue the zigzag
                nb = path[1] if k == 0 else path[-2]
                if end_pendant and len(nbs) == 1 and _pendant_end(mol, nbs[0]):
                    a = -90.0 if pos[i][1] < pos[nb][1] else 90.0  # a low vertex's pendants point down
                    p = at(pos[i], a)
                    if nbs[0] in systems:
                        place_ring(nbs[0], p, a)
                    else:
                        pos[nbs[0]] = p
                        grow(nbs[0], free(nbs[0]), a, 0)
                    continue
                a_in = ang(pos[nb], pos[i])
                turn = 0
                if len(path) > 2:
                    nb2 = path[2] if k == 0 else path[-3]
                    d = (a_in - ang(pos[nb2], pos[nb]) + 180) % 360 - 180
                    turn = (d > 0) - (d < 0)
                grow(i, nbs, a_in, turn)
    except _Clash:
        return False
    if len(pos) != mol.GetNumAtoms():
        return False
    bonded = {frozenset((x.GetBeginAtomIdx(), x.GetEndAtomIdx())) for x in mol.GetBonds()}
    seg = segs(mol)
    n = max(seg)

    def apart(x, y):  # two units of a copolymer: finish() stretches or shifts the bond between them
        return seg[x] != seg[y] and 1 <= seg[x] < n and 1 <= seg[y] < n

    ids = list(pos)
    for x in range(len(ids)):
        for y in range(x + 1, len(ids)):
            if frozenset((ids[x], ids[y])) not in bonded and not apart(ids[x], ids[y]) \
                    and math.dist(pos[ids[x]], pos[ids[y]]) < 0.6 * b:
                return False
    for i, (x, y) in pos.items():
        conf.SetAtomPosition(i, (x, y, 0.0))
    return True


class _Clash(Exception):
    pass


def _pendant_end(mol: Chem.Mol, i: int) -> bool:
    a = mol.GetAtomWithIdx(i)
    return mol.GetRingInfo().NumAtomRings(i) > 0 or a.HasProp(chem.ABBREV_PROP)


def chain_layout(mol: Chem.Mol) -> bool:
    """A species with one wavy chain end (spec chain_ends; style-spec.md §17) drawn as polymer_x1.0
    draws a growing chain: the chain end on the left, the longest acyclic chain from it (not
    through rings or abbreviation labels) on a horizontal 120 deg zigzag, pendants below, and a
    ring or label at its far end hanging straight down as a pendant; if it would meet the pendant
    before it, the bond leaving that pendant's atom is CHAIN_STRETCH x long with its rise kept
    (failing that, the zigzag continues); the rest as _tree_layout.
    Returns False (layout untouched) for any other species or when the drawing would clash."""
    from rdkit import Geometry

    ends = [a.GetIdx() for a in mol.GetAtoms() if a.HasProp(POLY_END) and a.GetProp(POLY_END) == "wavy"]
    if len(ends) != 1 or is_polymer(mol):
        return False
    path = _longest(mol, ends[0], -1)
    if len(path) < 3 or any(_linear(mol.GetAtomWithIdx(i)) for i in path[1:-1]):
        return False
    on = set(path)
    pend = [k for k, i in enumerate(path) if any(nb.GetIdx() not in on and nb.GetAtomicNum() != 1
                                                 for nb in mol.GetAtomWithIdx(i).GetNeighbors())]
    phase = 0 if sum(k % 2 == 0 for k in pend) >= sum(k % 2 == 1 for k in pend) else 1
    b = chem.STANDARD_BOND
    keep = Chem.Mol(mol)

    last = len(path) - 1
    before = [k for k in pend if k < last]
    cut = before[-1] + 1 if before else last  # the bond leaving the pendant before the far end's

    def pinned(stretch: float) -> None:
        """The zigzag, the bond into path[cut] `stretch` x long with its rise kept (as a stretched
        crossing bond). The depictor lays out the unstretched zigzag (it bends rings round a long
        pinned bond); the stretch moves the pinned atoms only, so the rings keep their shape."""
        run = b * math.cos(math.radians(30))
        cmap = {i: Geometry.Point2D(k * run, -b / 2 if (k + phase) % 2 == 0 else 0.0) for k, i in enumerate(path)}
        m = chem.pinned_layout(chem.dative_as_single(mol), cmap)
        chem.take_conformer(mol, m)
        chem.chicken_feet(mol, fixed=frozenset(cmap))
        dx = math.sqrt((stretch * b) ** 2 - (b / 2) ** 2) - run
        conf = mol.GetConformer()
        for k in range(cut, len(path)):
            q = conf.GetAtomPosition(path[k])
            conf.SetAtomPosition(path[k], (q.x + dx, q.y, 0.0))

    pinned(1.0)
    if _tree_layout(mol, path, phase, end_pendant=True):
        return True
    pinned(CHAIN_STRETCH)  # the far end's pendant would meet the one before it: stretch the bond leaving that one
    if _tree_layout(mol, path, phase, end_pendant=True):
        return True
    pinned(1.0)
    if _tree_layout(mol, path, phase):  # still clashing: continue the zigzag instead
        return True
    if keep.GetNumConformers():
        chem.take_conformer(mol, keep)
    return False


def _upright_pairs(mol: Chem.Mol, path: list[int], phase: int) -> None:
    """A backbone atom with two pendant branches (PMMA's C(CH3)(CO2Me)) has them upright, as
    polymer_x1.0 draws them: the larger away from the chain (below a low vertex), the smaller
    straight the other way, between the backbone bonds. Each branch turns rigidly."""
    pts = chem.coords(mol)  # y down
    on = set(path)
    for k, i in enumerate(path):
        nbs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(i).GetNeighbors()
               if nb.GetIdx() not in on and nb.GetAtomicNum() != 1]
        if len(nbs) != 2:
            continue
        low = (k + phase) % 2 == 0
        branches = sorted((branch(mol, j, i) for j in nbs), key=len)
        c = pts[i]
        for br, down in ((branches[1], low), (branches[0], not low)):
            want = math.atan2(1.0 if down else -1.0, 0.0)
            j = next(x for x in br if x in nbs)
            have = math.atan2(pts[j][1] - c[1], pts[j][0] - c[0])
            r = want - have
            cr, sr = math.cos(r), math.sin(r)
            for x in br:
                dx, dy = pts[x][0] - c[0], pts[x][1] - c[1]
                pts[x] = (c[0] + dx * cr - dy * sr, c[1] + dx * sr + dy * cr)
    chem.set_coords(mol, pts)


def orient(mol: Chem.Mol, level: bool = False) -> None:
    """Turn the laid-out conformer so the backbone (head chain end to tail chain end) runs left to
    right along x (its principal axis; `level`: it already does, a pinned zigzag), and mirror it
    top to bottom if most pendant atoms sit above it."""
    seg = segs(mol)
    n = max(seg)
    path = _backbone(mol)
    pts = chem.coords(mol)
    pp = [pts[i] for i in path]
    cx, cy = sum(p[0] for p in pp) / len(pp), sum(p[1] for p in pp) / len(pp)
    sxx = sum((p[0] - cx) ** 2 for p in pp)
    syy = sum((p[1] - cy) ** 2 for p in pp)
    sxy = sum((p[0] - cx) * (p[1] - cy) for p in pp)
    ang = 0.0 if level else 0.5 * math.atan2(2 * sxy, sxx - syy)  # principal axis, y down
    d = (math.cos(ang), math.sin(ang))
    if (pp[-1][0] - pp[0][0]) * d[0] + (pp[-1][1] - pp[0][1]) * d[1] < 0:
        d = (-d[0], -d[1])
    c, s = d
    out = [((x - cx) * c + (y - cy) * s, -(x - cx) * s + (y - cy) * c) for x, y in pts]  # d -> +x
    on_path = set(path)
    pend = [out[i][1] for i in range(len(out)) if i not in on_path and 1 <= seg[i] <= n - 1]
    if pend and sum(pend) / len(pend) < 0:  # pendants above the backbone: mirror (wedges come later)
        out = [(x, -y) for x, y in out]
    chem.set_coords(mol, out)
