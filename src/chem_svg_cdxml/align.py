"""Scheme alignment (M2): a product takes the coordinates of the atoms it shares with the species it
is drawn from (atom maps, else the MCS), and only the rest is laid out. correspondence finds the
shared atoms, align_coords lays the product out around them; stable_core, terminal_extension and
order_change_extension choose which of them to hold. chem.prepare calls it."""

from __future__ import annotations

import math
import statistics
import zlib

from rdkit import Chem, Geometry
from rdkit.Chem import rdCoordGen, rdDepictor, rdFMCS

from .chem import (ABBREV_PROP, STANDARD_BOND, chicken_feet, coords, dative_as_single, idx_by_map, label_info,
                   prefer_coordgen, take_conformer)
from .geometry import point_in_polygon

MCS_TIMEOUT = 2  # s
ALIGN_TOL = 1e-4  # A; matched atoms must hold their reference position this closely


def _mcs_copy(mol: Chem.Mol) -> Chem.Mol:
    """Copy for MCS: aromaticity perceived (so Kekulé forms don't matter) and each atom's
    isotope set to its element, or to a per-label code for abbreviations (OMe != OBn)."""
    c = Chem.Mol(mol)
    for a in c.GetAtoms():
        if a.GetAtomicNum():
            a.SetIsotope(a.GetAtomicNum())
        else:  # a stable per-label code below the map codes (1000 + map)
            lab = a.GetProp("atomLabel") if a.HasProp("atomLabel") else ""
            a.SetIsotope(200 + zlib.crc32(lab.encode()) % 700 if lab else 199)
    Chem.FastFindRings(c)
    Chem.SetAromaticity(c)
    return c


def _attach_element(a: Chem.Atom) -> str | None:
    """The element an atom stands for at its position: its own, or a label's attachment element
    (OTBS, OTf: O); None for a text label."""
    if a.GetAtomicNum():
        return a.GetSymbol()
    if not (a.HasProp(ABBREV_PROP) or a.HasProp("atomLabel") or a.HasProp("molFileAlias")):
        return None
    el = label_info(a).element
    return None if el == "*" else el


def _attached_leaves(ref: Chem.Mol, mol: Chem.Mol, pairs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """`pairs` plus the unmatched terminal atoms the MCS left off a matched atom because one side
    is an abbreviation: diol's CH2-OH and the silyl ether's CH2-OTBS (O vs a label attached through
    O), or OTBS vs OTf. Paired only where each side has exactly one such atom of that element on
    the matched atom."""
    if not pairs:
        return pairs
    r_used, m_used = {r for r, _ in pairs}, {m for _, m in pairs}
    extra = []
    for r, m in pairs:
        def leaves(x: Chem.Mol, i: int, used: set[int]) -> dict[str, list[int]]:
            out: dict[str, list[int]] = {}
            for n in x.GetAtomWithIdx(i).GetNeighbors():
                el = _attach_element(n)
                if n.GetIdx() not in used and n.GetDegree() == 1 and el:
                    out.setdefault(el, []).append(n.GetIdx())
            return out
        lr, lm = leaves(ref, r, r_used), leaves(mol, m, m_used)
        for el in lr.keys() & lm.keys():
            a, b = lr[el], lm[el]
            if len(a) == 1 and len(b) == 1 and (ref.GetAtomWithIdx(a[0]).GetAtomicNum() == 0
                                                or mol.GetAtomWithIdx(b[0]).GetAtomicNum() == 0):
                extra.append((a[0], b[0]))
                r_used.add(a[0])
                m_used.add(b[0])
    return pairs + extra


def correspondence(ref: Chem.Mol, mol: Chem.Mol) -> list[tuple[int, int]]:
    """(reference atom idx, atom idx) pairs: _correspondence's, plus the terminal atoms an
    abbreviation kept out of it (_attached_leaves: CH2-OH and CH2-OTBS)."""
    return _attached_leaves(ref, mol, _correspondence(ref, mol))


def _correspondence(ref: Chem.Mol, mol: Chem.Mol) -> list[tuple[int, int]]:
    """(reference atom idx, atom idx) pairs. With at least two shared atom-map numbers: a maximum
    common substructure seeded by them (each shared map its own atom type, other atoms by element
    or abbreviation, any bond order, rings only to rings, so cyclohexene's C=C still matches
    norcarane's C–C and its unmapped CH2s count), or the map pairs alone if that MCS leaves a map
    out. Else the maximum common substructure (same elements and abbreviations, same bond orders
    with aromatic rings matched as aromatic, complete rings only). Fewer than 3 atoms: none."""
    maps_r = idx_by_map(ref)
    maps_m = idx_by_map(mol)
    common = sorted(maps_r.keys() & maps_m.keys())
    r, m = _mcs_copy(ref), _mcs_copy(mol)
    if len(common) >= 2:
        by_map = [(maps_r[k], maps_m[k]) for k in common]
        for k in common:
            r.GetAtomWithIdx(maps_r[k]).SetIsotope(1000 + k)
            m.GetAtomWithIdx(maps_m[k]).SetIsotope(1000 + k)
        res = rdFMCS.FindMCS([r, m], atomCompare=rdFMCS.AtomCompare.CompareIsotopes,
                             bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
                             timeout=MCS_TIMEOUT)
        if res.numAtoms <= len(common):
            return by_map
        patt = Chem.MolFromSmarts(res.smartsString)
        pairs = list(zip(r.GetSubstructMatch(patt), m.GetSubstructMatch(patt)))
        return pairs if set(by_map) <= set(pairs) else by_map
    res = rdFMCS.FindMCS([r, m], atomCompare=rdFMCS.AtomCompare.CompareIsotopes,
                         bondCompare=rdFMCS.BondCompare.CompareOrder, ringMatchesRingOnly=True,
                         completeRingsOnly=True, timeout=MCS_TIMEOUT)
    if res.numAtoms < 3:
        return _swapped_end(r, m)
    patt = Chem.MolFromSmarts(res.smartsString)
    return list(zip(r.GetSubstructMatch(patt), m.GetSubstructMatch(patt)))


def order_change_extension(ref: Chem.Mol, mol: Chem.Mol, pairs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """`pairs` (an unmapped correspondence, matched with equal bond orders) grown across bonds whose
    order changed: a maximum common substructure seeded by them (each pair its own atom type, other
    atoms by element or abbreviation, any bond order, rings only to rings, complete rings only).
    An iminium turning its enamine (N=C to N–C, C–CH3 to C=CH2) matches on one side of the changed
    bonds only, and the other side was laid out afresh, sometimes mirrored (inbox 2026-12-07: the
    proline enamine's prolyl ring turned over). Empty when it adds nothing, the species share two
    atom maps (_correspondence already ignores bond orders then), or the seed doesn't survive."""
    if len(pairs) < 3:
        return []
    maps_r = {a.GetAtomMapNum() for a in ref.GetAtoms() if a.GetAtomMapNum()}
    maps_m = {a.GetAtomMapNum() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    if len(maps_r & maps_m) >= 2:
        return []
    r, m = _mcs_copy(ref), _mcs_copy(mol)
    for k, (i, j) in enumerate(pairs):
        r.GetAtomWithIdx(i).SetIsotope(1000 + k)
        m.GetAtomWithIdx(j).SetIsotope(1000 + k)
    res = rdFMCS.FindMCS([r, m], atomCompare=rdFMCS.AtomCompare.CompareIsotopes,
                         bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
                         completeRingsOnly=True, timeout=MCS_TIMEOUT)
    if res.numAtoms <= len(pairs):
        return []
    patt = Chem.MolFromSmarts(res.smartsString)
    out = list(zip(r.GetSubstructMatch(patt), m.GetSubstructMatch(patt)))
    return out if set(pairs) <= set(out) else []


def _swapped_end(r: Chem.Mol, m: Chem.Mol) -> list[tuple[int, int]]:
    """A small species whose one terminal atom changed (CH3CH2Br -> CH3CH2N3: two atoms in common, too
    few to align): the match with any element, kept when it differs in exactly one atom, terminal in both,
    so the new group takes the old one's place (r4 no_reaction, user 2026-12-04: N3 had landed on the far
    side). r, m: _mcs_copy()s (isotope = element or label code)."""
    res = rdFMCS.FindMCS([r, m], atomCompare=rdFMCS.AtomCompare.CompareAny,
                         bondCompare=rdFMCS.BondCompare.CompareOrder, ringMatchesRingOnly=True,
                         completeRingsOnly=True, timeout=MCS_TIMEOUT)
    if res.numAtoms < 3:
        return []
    patt = Chem.MolFromSmarts(res.smartsString)
    pairs = list(zip(r.GetSubstructMatch(patt), m.GetSubstructMatch(patt)))
    swapped = [(i, j) for i, j in pairs if r.GetAtomWithIdx(i).GetIsotope() != m.GetAtomWithIdx(j).GetIsotope()]
    if len(swapped) != 1:
        return []
    i, j = swapped[0]
    return pairs if r.GetAtomWithIdx(i).GetDegree() == 1 and m.GetAtomWithIdx(j).GetDegree() == 1 else []


def _scale_conformer(mol: Chem.Mol, k: float) -> None:
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (p.x * k, p.y * k, 0.0))


def _max_deviation(mol: Chem.Mol, ref: Chem.Mol, pairs) -> float:
    c, cr = mol.GetConformer(), ref.GetConformer()
    return max(math.dist((c.GetAtomPosition(m).x, c.GetAtomPosition(m).y),
                         (cr.GetAtomPosition(r).x, cr.GetAtomPosition(r).y)) for r, m in pairs)


class AlignmentError(RuntimeError):
    """align_coords could not hold the matched atoms at the reference's coordinates."""


def align_coords(mol: Chem.Mol, ref: Chem.Mol, pairs: list[tuple[int, int]], chicken_foot: bool = True) -> None:
    """Lay out `mol` with the matched atoms fixed at the reference's coordinates. CoordGen
    (coordMap) first; it holds them only to ~0.005 A, so if that misses ALIGN_TOL use RDKit's
    GenerateDepictionMatching2DStructure, which holds them exactly. RDKit lays new atoms out at
    1.5 A bonds, so the reference is scaled to 1.5 A for it and the result scaled back."""
    conf = ref.GetConformer()
    params = rdCoordGen.CoordGenParams()
    params.SetCoordMap({m: Geometry.Point2D(conf.GetAtomPosition(r).x, conf.GetAtomPosition(r).y)
                        for r, m in pairs})
    m = dative_as_single(mol)
    rdCoordGen.AddCoords(m, params)
    take_conformer(mol, m)
    pinned = frozenset(mi for _, mi in pairs) if chicken_foot else None
    if chicken_foot:
        chicken_feet(mol, fixed=pinned)
    if _max_deviation(mol, ref, pairs) <= ALIGN_TOL:
        return
    pts = coords(ref)
    med = statistics.median(math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in ref.GetBonds())
    tmp = Chem.Mol(dative_as_single(ref))
    _scale_conformer(tmp, STANDARD_BOND / med)
    with prefer_coordgen(True):  # as before 12-16, when layout_2d left CoordGen on for the process
        rdDepictor.GenerateDepictionMatching2DStructure(m, tmp, list(pairs), -1, True)
    take_conformer(mol, m)
    _scale_conformer(mol, med / STANDARD_BOND)
    if chicken_foot:
        chicken_feet(mol, fixed=pinned)
    dev = _max_deviation(mol, ref, pairs)
    if dev > ALIGN_TOL:
        raise AlignmentError(f"alignment left matched atoms {dev:.4f} A from their reference positions")


def outward_hs(mol: Chem.Mol) -> None:
    """Move each terminal H that lies inside a ring through its own atom to the widest gap
    between that atom's other bonds that is not inside one of its rings, at the same bond length.
    Pinning (align_coords) holds a ring-fusion atom's ring bonds where the reference had them and
    CoordGen can then put its new H (show_h) inside a ring, crowding its bonds (inbox 2026-12-04:
    a quinone Diels-Alder adduct's fusion H's inside the enone's rings). Wedges are worked out
    later from the coordinates, so the stereo stays right."""
    pts = coords(mol)
    rings = mol.GetRingInfo().AtomRings()
    conf = mol.GetConformer()
    for h in mol.GetAtoms():
        if h.GetAtomicNum() != 1 or h.GetDegree() != 1:
            continue
        c = h.GetNeighbors()[0].GetIdx()
        own = [[pts[i] for i in r] for r in rings if c in r]
        if not any(point_in_polygon(pts[h.GetIdx()], poly) for poly in own):
            continue
        p, r = pts[c], math.dist(pts[c], pts[h.GetIdx()])
        angs = sorted(math.atan2(pts[n.GetIdx()][1] - p[1], pts[n.GetIdx()][0] - p[0])
                      for n in mol.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != h.GetIdx())
        best = None
        for a, b in zip(angs, angs[1:] + [angs[0] + 2 * math.pi]):
            mid = (a + b) / 2
            q = (p[0] + r * math.cos(mid), p[1] + r * math.sin(mid))
            if not any(point_in_polygon(q, poly) for poly in own) and (best is None or b - a > best[0]):
                best = (b - a, q)
        if best:
            conf.SetAtomPosition(h.GetIdx(), (best[1][0], -best[1][1], 0.0))
            pts[h.GetIdx()] = best[1]


def stable_core(ref: Chem.Mol, mol: Chem.Mol, pairs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """The matched atoms worth pinning: those whose neighbor count is unchanged, and of them only
    the largest connected group. An atom that changes its neighbors (the sp3 C of a sigma
    complex becoming sp2 in nitrobenzene) and what hangs off it are laid out afresh, so their
    bonds get proper angles. None if that leaves fewer than 3 atoms (prepare then orients
    the species' own layout instead of pinning it)."""
    keep = {m: r for r, m in pairs if ref.GetAtomWithIdx(r).GetDegree() == mol.GetAtomWithIdx(m).GetDegree()
            or _bent_by_loss(ref, mol, r, m, pairs)}
    if len(keep) == len(pairs):
        return pairs if len(pairs) >= 3 else []
    groups, seen = [], set()
    for start in keep:
        if start in seen:
            continue
        group, todo = set(), [start]
        while todo:
            a = todo.pop()
            if a in group:
                continue
            group.add(a)
            todo += [n.GetIdx() for n in mol.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx() in keep]
        seen |= group
        groups.append(group)
    best = max(groups, key=len, default=set())
    if len(best) < 3:
        return []
    return [(r, m) for r, m in pairs if m in best]


BENT_KEEP_DEG = (100.0, 140.0)  # unmeasured: a trigonal atom left with two bonds this far apart keeps them (_bent_by_loss)


def _bent_by_loss(ref: Chem.Mol, mol: Chem.Mol, r: int, m: int, pairs: list[tuple[int, int]]) -> bool:
    """Reference atom r, trigonal and atom-mapped to m, that only loses a neighbor and keeps the
    other two bonds at a bent angle (BENT_KEEP_DEG) in the reference: diphenyldiazomethane's C turning
    diphenylcarbene's. Its two bonds already have the angle of a bent two-coordinate atom, so it
    stays pinned with what hangs off it (user review 2026-12-02: m4_carbene's carbene kept the
    reactant's horizontal diphenylmethylene)."""
    a, b = ref.GetAtomWithIdx(r), mol.GetAtomWithIdx(m)
    if a.GetDegree() != 3 or b.GetDegree() != 2 or not a.GetAtomMapNum() or a.GetAtomMapNum() != b.GetAtomMapNum():
        return False  # mapped atoms only: the spec says they are the same atom
    to_ref = dict((mm, rr) for rr, mm in pairs)
    nbs = [to_ref.get(n.GetIdx()) for n in b.GetNeighbors()]
    if None in nbs or any(ref.GetBondBetweenAtoms(r, n) is None for n in nbs):
        return False
    pts = coords(ref)
    p, q, t = pts[r], pts[nbs[0]], pts[nbs[1]]
    v, w = (q[0] - p[0], q[1] - p[1]), (t[0] - p[0], t[1] - p[1])
    cos = (v[0] * w[0] + v[1] * w[1]) / max(math.hypot(*v) * math.hypot(*w), 1e-12)
    ang = math.degrees(math.acos(max(-1.0, min(1.0, cos))))
    return BENT_KEEP_DEG[0] <= ang <= BENT_KEEP_DEG[1]


def terminal_extension(ref: Chem.Mol, mol: Chem.Mol, pairs: list[tuple[int, int]],
                       core: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """`core` plus the matched atoms it left out that are terminal in the reference or in `mol`
    and bonded in both to a core atom: an OH turning OTBS (or back) keeps its bond's direction,
    and only what it gains is laid out afresh. Unchanged if there are none (or no core)."""
    if not core:
        return core
    in_core = {m: r for r, m in core}
    extra = []
    for r, m in pairs:
        if m in in_core or min(ref.GetAtomWithIdx(r).GetDegree(), mol.GetAtomWithIdx(m).GetDegree()) != 1:
            continue
        if any(n.GetIdx() in in_core and ref.GetBondBetweenAtoms(r, in_core[n.GetIdx()]) is not None
               for n in mol.GetAtomWithIdx(m).GetNeighbors()):
            extra.append((r, m))
    return core + extra
