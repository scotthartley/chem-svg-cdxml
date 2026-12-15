"""Atropisomers: a biaryl's axial chirality drawn as atrop_x1.0 draws it (style-spec.md §24).

Each half of the biaryl is drawn flat and marked as a ring seen in perspective: its ring edge parallel to the
axis, farthest on its forward side, bold (Bond.persp "bold"), the two ring bonds beside it wedges wide at the
edge ("wedge"), the ring's other bonds mitered strips ("plain"; haptic_draw.ring_polygons). The two halves'
forward sides are opposite (the rings tilted about 90° apart about the axis).

- mark (parse time): checks the spec's `axial` entries and tags the axis atoms; every atom gets its index in
  the whole parsed molecule (FULL_IDX) and the whole molecule is kept (before abbreviations collapse), so the
  configuration is judged on the real CIP ranks (OMe, PPh₂ as atoms, not labels).
- layout (after CoordGen, one axis not in a ring): each half keeps its own drawing; a on top, the axis
  vertical, each half's higher-ranked ortho atom to the right (`ortho: anti`: b's to the left).
- finish (to_molecule, on the final coordinates): the forward sides are chosen so that RDKit's CIP label of
  the axis (a molblock of the whole molecule with one wedge from a to its forward ortho atom) is the spec's
  config, then the marks are set; a Kekulé form with the bold edges double is chosen when one exists.
"""

from __future__ import annotations

import json
import math

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdDepictor

AXIS = "_atropAxis"  # on axis atom a: JSON {k, b (full idx), config P|M, ortho syn|anti}
AXIS_B = "_atropAxisB"  # on axis atom b: k
FULL = "_atropMol"  # on axis atom a: the whole parsed molecule (binary, hex)
FULL_IDX = "_atropFull"  # every atom: its index in the whole parsed molecule
USER_KEKULE = "_atropUserKekule"  # on axis atom a: the spec gave kekule (its bond orders are kept)
WRITTEN_AROMATIC = "_atropArom"  # every atom of a SMILES: written aromatic (lowercase); only those bonds may be re-Kekuléd
CONFIGS = {"Ra": "M", "Sa": "P", "M": "M", "P": "P"}  # Ra = M, Sa = P (style-spec.md §24)
PARALLEL_DEG = 10.0  # a marked edge is within this of parallel to the axis


def mark(mol: Chem.Mol, axes, user_kekule: bool = False, smiles: str | None = None) -> None:
    """Check the spec's `axial` entries (spec.Axial) on the parsed mol and tag it (module docstring). `smiles`:
    the species' SMILES, whose aromatic (lowercase) atoms are the ones a Kekulé form may be chosen for."""
    by_map = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    if smiles is not None:
        params = Chem.SmilesParserParams()
        params.removeHs, params.sanitize = False, False
        raw = Chem.MolFromSmiles(smiles, params)
        for k in range(min(raw.GetNumAtoms(), mol.GetNumAtoms()) if raw is not None else 0):
            mol.GetAtomWithIdx(k).SetBoolProp(WRITTEN_AROMATIC, raw.GetAtomWithIdx(k).GetIsAromatic())
    for a in mol.GetAtoms():
        a.SetIntProp(FULL_IDX, a.GetIdx())
    full = Chem.Mol(mol)
    used: set[int] = set()
    for k, ax in enumerate(axes):
        m, n = ax.pair()
        where = f"axial {ax.axis}"
        for x in (m, n):
            if x not in by_map:
                raise ValueError(f"{where}: no atom has map number {x}")
        i, j = by_map[m], by_map[n]
        bond = mol.GetBondBetweenAtoms(i, j)
        if bond is None:
            raise ValueError(f"{where}: atoms {m} and {n} are not bonded")
        if bond.GetBondType() != Chem.BondType.SINGLE:
            raise ValueError(f"{where}: the axis must be a single bond")
        for x, y, mp in ((i, j, m), (j, i, n)):
            ring_nbs = [nb for nb in mol.GetAtomWithIdx(x).GetNeighbors()
                        if nb.GetIdx() != y and mol.GetBondBetweenAtoms(x, nb.GetIdx()).IsInRing()
                        and nb.GetAtomicNum() != 1]
            if not mol.GetAtomWithIdx(x).IsInRing() or len(ring_nbs) != 2 or mol.GetAtomWithIdx(x).GetDegree() != 3:
                raise ValueError(f"{where}: atom {mp} must be a ring atom with two ring neighbours (an aryl carbon) "
                                 "besides the axis bond")
        if used & {i, j}:
            raise ValueError(f"{where}: an axis atom is in two axes")
        used |= {i, j}
        a = mol.GetAtomWithIdx(i)
        a.SetProp(AXIS, json.dumps({"k": k, "b": j, "config": CONFIGS[ax.config], "ortho": ax.ortho, "name": ax.axis}))
        mol.GetAtomWithIdx(j).SetIntProp(AXIS_B, k)
        a.SetProp(FULL, full.ToBinary().hex())
        if user_kekule:
            a.SetBoolProp(USER_KEKULE, True)


def axes(mol: Chem.Mol) -> list[tuple[int, int, dict]]:
    """(a idx, b idx, info) per axis of a tagged (possibly condensed) mol."""
    by_full = {a.GetIntProp(FULL_IDX): a.GetIdx() for a in mol.GetAtoms() if a.HasProp(FULL_IDX)}
    out = []
    for a in mol.GetAtoms():
        if a.HasProp(AXIS):
            info = json.loads(a.GetProp(AXIS))
            out.append((a.GetIdx(), by_full[info["b"]], info))
    return sorted(out, key=lambda t: t[2]["k"])


def has_axes(mol: Chem.Mol) -> bool:
    return any(a.HasProp(AXIS) for a in mol.GetAtoms())


def _full(mol: Chem.Mol, a: int) -> Chem.Mol:
    return Chem.Mol(bytes.fromhex(mol.GetAtomWithIdx(a).GetProp(FULL)))


def _orthos(mol: Chem.Mol, x: int, y: int) -> list[int]:
    return [nb.GetIdx() for nb in mol.GetAtomWithIdx(x).GetNeighbors() if nb.GetIdx() != y and nb.GetAtomicNum() != 1]


def _ortho_key(full: Chem.Mol, o: int, x: int, depth: int = 4) -> tuple:
    """An ortho atom's priority for the layout (which ortho goes right): its atomic number, then each sphere's
    atomic numbers (implicit H's as 1) going out from it, not back through axis atom x; compared CIP-wise, sphere
    by sphere, largest first. A layout choice only: the configuration is RDKit's CIP label (_label)."""
    seen, shell, key = {x, o}, [o], [(full.GetAtomWithIdx(o).GetAtomicNum(),)]
    for _ in range(depth):
        nums, nxt = [], []
        for u in shell:
            a = full.GetAtomWithIdx(u)
            nums += [1] * a.GetTotalNumHs()
            for nb in a.GetNeighbors():
                if nb.GetIdx() not in seen:
                    seen.add(nb.GetIdx())
                    nxt.append(nb.GetIdx())
                    nums.append(nb.GetAtomicNum())
        key.append(tuple(sorted(nums, reverse=True)))
        shell = nxt
    return tuple(key)


# --------------------------------------------------------------------------- layout


def layout(mol: Chem.Mol) -> bool:
    """The halves syn (or anti), the axis vertical, a on top (module docstring), on mol's 2D conformer
    (chem.coords: y down).
    Only for one axis whose bond is in no ring; False (layout kept) otherwise."""
    found = axes(mol)
    if len(found) != 1:
        return False
    a, b, info = found[0]
    from .chem import coords, set_coords, side_of
    pts = coords(mol)
    full = _full(mol, a)
    if mol.GetBondBetweenAtoms(a, b).IsInRing():  # a BINOL phosphate: the whole turned, a on top, mirrored
        ang = math.atan2(pts[b][1] - pts[a][1], pts[b][0] - pts[a][0])  # so a's top-ranked ortho is right
        c, s = math.cos(math.pi / 2 - ang), math.sin(math.pi / 2 - ang)
        new = [(c * (p[0] - pts[a][0]) - s * (p[1] - pts[a][1]), s * (p[0] - pts[a][0]) + c * (p[1] - pts[a][1])) for p in pts]
        fa = mol.GetAtomWithIdx(a).GetIntProp(FULL_IDX)
        top = max(_orthos(mol, a, b), key=lambda o: (_ortho_key(full, mol.GetAtomWithIdx(o).GetIntProp(FULL_IDX), fa), -o))
        if new[top][0] < 0:
            new = [(-x, y) for x, y in new]
        set_coords(mol, new)
        return True
    half_a = side_of(mol, a, b)
    L = math.dist(pts[a], pts[b])

    def placed(x: int, y: int, down: bool, group_right: bool) -> dict[int, tuple[float, float]]:
        """Half x turned so the axis x -> y points down (or up), x at its place, its top-ranked ortho right / left."""
        dx, dy = pts[y][0] - pts[x][0], pts[y][1] - pts[x][1]
        ang = math.atan2(dy, dx)
        want = math.pi / 2 if down else -math.pi / 2  # y down
        c, s = math.cos(want - ang), math.sin(want - ang)
        side = half_a if x == a else set(range(mol.GetNumAtoms())) - half_a
        out = {i: (c * (pts[i][0] - pts[x][0]) - s * (pts[i][1] - pts[x][1]),
                   s * (pts[i][0] - pts[x][0]) + c * (pts[i][1] - pts[x][1])) for i in side}
        orth = _orthos(mol, x, y)
        fx = mol.GetAtomWithIdx(x).GetIntProp(FULL_IDX)
        top = max(orth, key=lambda o: (_ortho_key(full, mol.GetAtomWithIdx(o).GetIntProp(FULL_IDX), fx), -o))
        if (out[top][0] > 0) != group_right:
            out = {i: (-p[0], p[1]) for i, p in out.items()}
        return out
    new = placed(a, b, True, True)
    lower = placed(b, a, False, info["ortho"] != "anti")
    new.update({i: (p[0], p[1] + L) for i, p in lower.items()})
    set_coords(mol, [new[i] for i in range(mol.GetNumAtoms())])
    return True


# --------------------------------------------------------------------------- configuration


def _open_bond(full: Chem.Mol, fa: int, fb: int) -> int | None:
    """The bond to cut so axis fa-fb is in no ring of fewer than 8 atoms (RDKit 2026.09 perceives no axis in a
    smaller ring; a BINOL phosphate's is in a 7-ring): of the smallest ring holding the axis, the single bond
    in no other ring farthest from the axis atoms; None when there is none."""
    ax = full.GetBondBetweenAtoms(fa, fb).GetIdx()
    rings = sorted((r for r in full.GetRingInfo().BondRings() if ax in r), key=len)
    if not rings:
        return None
    dm = Chem.GetDistanceMatrix(full)
    counts = {}
    for r in full.GetRingInfo().BondRings():
        for bi in r:
            counts[bi] = counts.get(bi, 0) + 1
    best = None
    for bi in rings[0]:
        bd = full.GetBondWithIdx(bi)
        if bi == ax or bd.GetBondType() != Chem.BondType.SINGLE or counts[bi] != 1:
            continue
        d = min(dm[e][x] for e in (bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()) for x in (fa, fb))
        if best is None or d > best[0]:
            best = (d, bi)
    return None if best is None else best[1]


def _label(mol: Chem.Mol, a: int, b: int, front: int, opened: bool = False) -> str | None:
    """RDKit's CIP label (P / M) of axis a-b when a's ortho atom `front` is toward the viewer: a molblock of
    the whole molecule, its drawn atoms at mol's coordinates, with a wedge from a to `front`. `opened`: the
    axis's ring cut first (_open_bond)."""
    full = _full(mol, a)
    Chem.RemoveStereochemistry(full)
    for bd in full.GetBonds():
        bd.SetBondDir(Chem.BondDir.NONE)
    conf_m = mol.GetConformer()
    known, at_of = {}, {}
    for at in mol.GetAtoms():
        if at.HasProp(FULL_IDX):
            p = conf_m.GetAtomPosition(at.GetIdx())
            known[at.GetIntProp(FULL_IDX)] = (p.x, p.y)
            at_of[at.GetIntProp(FULL_IDX)] = at
    # atoms inside a collapsed label: the label's atom where it hangs from a drawn atom (its one unknown
    # neighbour there), else out along the exterior bisector of the atom they hang from
    todo = list(known)
    while todo:
        nxt = []
        for u in todo:
            fresh = [nb.GetIdx() for nb in full.GetAtomWithIdx(u).GetNeighbors() if nb.GetIdx() not in known]
            labels = [nb.GetIdx() for nb in at_of[u].GetNeighbors() if not nb.HasProp(FULL_IDX)] if u in at_of else []
            placed = [nb.GetIdx() for nb in full.GetAtomWithIdx(u).GetNeighbors() if nb.GetIdx() in known]
            out = [0.0, 0.0]
            for w in placed:
                d = math.dist(known[u], known[w]) or 1.0
                out[0] -= (known[w][0] - known[u][0]) / d
                out[1] -= (known[w][1] - known[u][1]) / d
            norm = math.hypot(*out) or 1.0
            for k, w in enumerate(fresh):
                if len(fresh) == 1 and len(labels) == 1:
                    p = conf_m.GetAtomPosition(labels[0])
                    known[w] = (p.x, p.y)
                else:
                    ang = math.atan2(out[1], out[0]) + (k - (len(fresh) - 1) / 2) * 0.6
                    known[w] = (known[u][0] + 1.5 * math.cos(ang), known[u][1] + 1.5 * math.sin(ang))
                nxt.append(w)
        todo = nxt
    conf = Chem.Conformer(full.GetNumAtoms())
    conf.Set3D(False)  # a drawing: RDKit reads the wedge as 2D stereo
    for i in range(full.GetNumAtoms()):
        x, y = known.get(i, (0.0, 0.0))
        conf.SetAtomPosition(i, (x, y, 0.0))
    full.RemoveAllConformers()
    full.AddConformer(conf, assignId=True)
    fa, fb, ff = (mol.GetAtomWithIdx(i).GetIntProp(FULL_IDX) for i in (a, b, front))
    # a wedge to `front`, or (a stereo mark on a double bond means nothing) a hash to the other ortho atom
    fo = next(nb.GetIdx() for nb in full.GetAtomWithIdx(fa).GetNeighbors() if nb.GetIdx() not in (fb, ff))
    mark, to = (Chem.BondDir.BEGINWEDGE, ff)
    if full.GetBondBetweenAtoms(fa, ff).GetBondType() != Chem.BondType.SINGLE:
        mark, to = (Chem.BondDir.BEGINDASH, fo)
    rw = Chem.RWMol(full)
    bd = rw.GetBondBetweenAtoms(fa, to)
    if bd.GetBeginAtomIdx() != fa:
        bt = bd.GetBondType()
        rw.RemoveBond(fa, to)
        rw.AddBond(fa, to, bt)
    rw.GetBondBetweenAtoms(fa, to).SetBondDir(mark)
    if opened:
        cut = _open_bond(full, fa, fb)
        if cut is None:
            return None
        bd = full.GetBondWithIdx(cut)
        rw.RemoveBond(bd.GetBeginAtomIdx(), bd.GetEndAtomIdx())
    back = Chem.MolFromMolBlock(Chem.MolToMolBlock(rw.GetMol()), sanitize=True, removeHs=False)
    if back is None:
        return None
    axis = back.GetBondBetweenAtoms(fa, fb)
    if axis.GetStereo() not in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW):
        return None
    rdCIPLabeler.AssignCIPLabels(back)
    return axis.GetProp("_CIPCode") if axis.HasProp("_CIPCode") else None


# --------------------------------------------------------------------------- marks


def _ring_system(m, x: int, y: int) -> list[list[int]]:
    """Half x's rings: those through x and those fused to them (sharing a bond), not a ring holding x-y."""
    rings = [r for r in m.rings if not (x in r and y in r)]
    out = [r for r in rings if x in r]
    grown = True
    while grown:
        grown = False
        for r in rings:
            if r in out:
                continue
            if any(len(set(r) & set(q)) >= 2 for q in out):
                out.append(r)
                grown = True
    return out


def _edge(m, x: int, y: int, side: int):
    """(ring, i, j): half x's marked edge on `side` (+1 right of x -> y on screen, y down; -1 left), or None."""
    from .geometry import dot, perp, sub, unit
    px = m.atoms[x].p
    u = unit(sub(m.atoms[y].p, px))
    n = perp(u)
    rings = _ring_system(m, x, y)
    best = None
    for r in rings:
        for k in range(len(r)):
            i, j = r[k], r[(k + 1) % len(r)]
            if sum(1 for q in rings if i in q and j in q) != 1:
                continue  # a fusion bond
            e = unit(sub(m.atoms[j].p, m.atoms[i].p))
            if math.degrees(math.acos(min(1.0, abs(dot(e, u))))) > PARALLEL_DEG:
                continue
            mid = ((m.atoms[i].x + m.atoms[j].x) / 2, (m.atoms[i].y + m.atoms[j].y) / 2)
            d = dot(sub(mid, px), n) * side
            if d > 0.1 and (best is None or d > best[0]):
                best = (d, r, i, j)
    return None if best is None else best[1:]


def _bond(m, i: int, j: int):
    return next(b for b in m.bonds if {b.a, b.b} == {i, j})


def _set_marks(m, ring: list[int], i: int, j: int) -> None:
    n = len(ring)
    for k in range(n):
        b = _bond(m, ring[k], ring[(k + 1) % n])
        if b.persp is None:
            b.persp = "plain"
    _bond(m, i, j).persp = "bold"
    for end in (i, j):
        k = ring.index(end)
        for nb in (ring[k - 1], ring[(k + 1) % n]):
            if nb in (i, j):
                continue
            b = _bond(m, end, nb)
            b.a, b.b = nb, end  # narrow away from the bold edge
            b.persp = "wedge"
    if ring not in m.persp_rings:
        m.persp_rings.append(list(ring))


def _side(m, x: int, y: int, edge: tuple[int, int]) -> int:
    """The side of axis x -> y (+1 right on screen, y down) a marked edge is on."""
    from .geometry import dot, perp, sub, unit
    mid = ((m.atoms[edge[0]].x + m.atoms[edge[1]].x) / 2, (m.atoms[edge[0]].y + m.atoms[edge[1]].y) / 2)
    return 1 if dot(sub(mid, m.atoms[x].p), perp(unit(sub(m.atoms[y].p, m.atoms[x].p)))) > 0 else -1


def _mirror_half(mol: Chem.Mol, m, x: int, y: int, name: str) -> None:
    """Half x (the atoms reached from x without crossing x-y) mirrored across the axis line, in the drawn
    Molecule and in mol's conformer (as flip_about)."""
    from .chem import molecule_side_of
    if mol.GetBondBetweenAtoms(x, y).IsInRing():
        raise ValueError(f"axial {name}: its configuration needs a half mirrored, and the axis is in a ring; "
                         "give the other configuration of the axis marked first, or reorder `axial`")
    atoms = molecule_side_of(m, x, y)
    conf = mol.GetConformer()

    def reflect(p, q0, q1):
        dx, dy = q1[0] - q0[0], q1[1] - q0[1]
        t = ((p[0] - q0[0]) * dx + (p[1] - q0[1]) * dy) / (dx * dx + dy * dy)
        fx, fy = q0[0] + t * dx, q0[1] + t * dy
        return (2 * fx - p[0], 2 * fy - p[1])
    q0, q1 = m.atoms[x].p, m.atoms[y].p
    c0, c1 = conf.GetAtomPosition(x), conf.GetAtomPosition(y)
    for i in atoms:
        m.atoms[i].x, m.atoms[i].y = reflect(m.atoms[i].p, q0, q1)
        p = conf.GetAtomPosition(i)
        nx, ny = reflect((p.x, p.y), (c0.x, c0.y), (c1.x, c1.y))
        conf.SetAtomPosition(i, (nx, ny, p.z))


def _config_side(mol: Chem.Mol, m, a: int, b: int, info: dict) -> int:
    """The side (+1 right of a -> b on screen) of half a's forward ortho atom that gives the spec's config."""
    from .geometry import dot, perp, sub, unit
    n = perp(unit(sub(m.atoms[b].p, m.atoms[a].p)))
    side_of = {o: (1 if dot(sub(m.atoms[o].p, m.atoms[a].p), n) > 0 else -1) for o in _orthos(mol, a, b)}
    if len(set(side_of.values())) != 2:
        raise ValueError(f"axial {info['name']}: the ortho atoms of the axis are drawn on one side of it")
    front = next(o for o, sd in side_of.items() if sd == 1)
    got = _label(mol, a, b, front)
    if got is None and mol.GetBondBetweenAtoms(a, b).IsInRing():
        got = _label(mol, a, b, front, opened=True)
    if got is None:
        raise ValueError(f"axial {info['name']}: RDKit finds no axial chirality about this bond (each axis atom "
                         "needs two different ortho neighbours)")
    return 1 if got == info["config"] else -1


def finish(mol: Chem.Mol, m) -> None:
    """The marks on the drawn Molecule `m` (to_molecule; module docstring). A ring system two axes share is
    marked once, by the first; a later axis takes its side from those marks, and its other half is mirrored
    across the axis when that side gives the wrong configuration."""
    bold: list[int] = []
    marked: dict[frozenset, tuple[int, int]] = {}  # a half's ring system -> its bold edge
    for a, b, info in axes(mol):
        sys_of = {x: frozenset(i for r in _ring_system(m, x, y) for i in r) for x, y in ((a, b), (b, a))}
        s = _config_side(mol, m, a, b, info)  # half a's forward side; half b's is -s (a -> b's frame)
        fixed = {x: _side(m, x, y, marked[sys_of[x]]) for x, y in ((a, b), (b, a)) if sys_of[x] in marked}
        if a in fixed and b in fixed and fixed[a] != -fixed[b]:
            raise ValueError(f"axial {info['name']}: both halves are marked by other axes, the wrong way for this "
                             "configuration")
        for x, y, want in ((a, b, s), (b, a, s)):  # half x fixed: its side (x -> y frame) must be `want` (a) / s (b)
            if x in fixed and fixed[x] != want:
                _mirror_half(mol, m, y, x, info["name"])
                s = _config_side(mol, m, a, b, info)
        done = 0
        for x, y, sd in ((a, b, s), (b, a, s)):  # half b's forward side, -s in a -> b's frame, is s in its own
            if sys_of[x] in marked:
                done += 1
                continue
            e = _edge(m, x, y, sd)
            if e is not None:
                _set_marks(m, *e)
                marked[sys_of[x]] = (e[1], e[2])
                bold.append(_bond(m, e[1], e[2]).idx)
                done += 1
        if not done:
            raise ValueError(f"axial {info['name']}: neither half has a six-membered ring edge parallel to the axis "
                             "to mark (style-spec.md §24)")
        m.atrop.append({"axis": (a, b), "config": info["config"], "name": info["name"]})
    if bold and not any(at.HasProp(USER_KEKULE) for at in mol.GetAtoms()):
        _kekule_for(mol, m, bold)


def _kekule_for(mol: Chem.Mol, m, bold: list[int]) -> None:
    """Every bold edge double, when a Kekulé form of mol has it (fewest other changes)."""
    if all(m.bonds[i].order == 2 for i in bold):
        return
    try:
        sup = Chem.ResonanceMolSupplier(mol, Chem.KEKULE_ALL)
    except Exception:  # noqa: BLE001 (RDKit raises plain RuntimeErrors here)
        return
    def free(i: int) -> bool:  # a bond between atoms written aromatic: its Kekulé order is RDKit's, not the spec's
        bd = mol.GetBondWithIdx(i)
        return all(x.HasProp(WRITTEN_AROMATIC) and x.GetBoolProp(WRITTEN_AROMATIC)
                   for x in (bd.GetBeginAtom(), bd.GetEndAtom()))
    best = None
    for k in range(min(len(sup), 64)):
        r = sup[k]
        if r is None or any(r.GetBondWithIdx(i).GetBondType() != Chem.BondType.DOUBLE for i in bold):
            continue
        if r.GetNumAtoms() != mol.GetNumAtoms() or any(ra.GetFormalCharge() != a.GetFormalCharge()
                                                       for ra, a in zip(r.GetAtoms(), mol.GetAtoms())):
            continue
        orders = [{Chem.BondType.SINGLE: 1, Chem.BondType.DOUBLE: 2}.get(bd.GetBondType()) for bd in r.GetBonds()]
        if any(o is None and m.bonds[i].order in (1, 2) for i, o in enumerate(orders)):
            continue
        if any(o is not None and o != m.bonds[i].order and not free(i) for i, o in enumerate(orders)):
            continue
        diff = sum(1 for i, o in enumerate(orders) if o is not None and o != m.bonds[i].order)
        if best is None or diff < best[0]:
            best = (diff, orders)
    if best is None:
        return
    for i, o in enumerate(best[1]):
        if o is not None and m.bonds[i].order in (1, 2):
            m.bonds[i].order = o
