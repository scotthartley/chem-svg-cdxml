"""Transition states (style-spec.md §19; ts_x1.0): partial bonds, hydrogen bonds, δ+ / δ− and the ‡ brackets.

A transition state is not a molecule, so its SMILES is read in two ways (parse):
- the drawing: every bond as written; a bond listed in `partial` is a partial bond (a single bond in
  the SMILES is drawn dashed; a double bond, solid + dashed: ChemDraw's Order 1.5), one listed in
  `hbond` a hydrogen bond (dotted; one end must be an H atom);
- the chemistry: partial single and hydrogen bonds removed, partial double bonds single, the atoms
  on them keeping their H count (a partial bond counts half its order toward the valence check, a
  hydrogen bond nothing: the SN2 carbon has 3 + 0.5 + 0.5 = 4). RDKit sanitizes the rest, so a
  wrong SMILES still fails with its own message. An atom on a partial bond carries a map number, so
  it is bracketed and keeps the H count written; counted this way it must not exceed its valence.

Electron bookkeeping never sees a transition state: one can't be in a step with curved arrows or
in resonance (spec.py refuses it), so nothing pretends to push electrons through half bonds.

Layout (unmeasured rules, from the reference's look): an atom with two partial or hydrogen bonds
(the SN2 carbon, a transferred H) has them collinear; its other one to three bonds stand at 90°
(one), ±90° (two) or 90°, −60°, −120° (three: ts_x1.0's methyl, wedge and hash) from the line,
each carrying its branch. Partial single and hydrogen bonds out of rings are ts.partial_length x the
bond length (ts_x1.0: 1.50, n=5). With no orientation given, the first such center with three or
more bonds has its line horizontal, its first partial neighbour on the left.
"""

from __future__ import annotations

import math

from rdkit import Chem

from . import chem
from .chem import TS_PROP

HALF = {1: 0.5, 2: 1.5}  # a partial bond's share of its atoms' valence, by its SMILES order
OTHERS_DEG = {1: ([90.0],), 2: ([90.0, -90.0],), 3: ([90.0, -60.0, -120.0], [-90.0, 60.0, 120.0])}


def _name(a: Chem.Atom) -> str:
    return f"{a.GetSymbol()}:{a.GetAtomMapNum()}" if a.GetAtomMapNum() else f"{a.GetSymbol()} (atom {a.GetIdx() + 1})"


def _by_map(mol: Chem.Mol) -> dict[int, int]:
    return {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}


def _bond(mol: Chem.Mol, by_map: dict[int, int], pair: tuple[int, int], key: str) -> Chem.Bond:
    m, n = pair
    for x in (m, n):
        if x not in by_map:
            raise ValueError(f"transition_state.{key} {m}-{n}: no atom has map number {x}")
    b = mol.GetBondBetweenAtoms(by_map[m], by_map[n])
    if b is None:
        raise ValueError(f"transition_state.{key} {m}-{n}: atoms {m} and {n} are not bonded in the SMILES "
                         "(write the partial bond as an ordinary bond and list it here)")
    return b


def parse(smiles: str, partial: list[tuple[int, int]], hbond: list[tuple[int, int]],
          kekule: list[str] | None = None) -> Chem.Mol:
    """The drawing mol of a transition state (module docstring): every bond, TS_PROP on the partial
    and hydrogen bonds, explicit H counts on their atoms, no chirality there. Raises ValueError
    naming the key or the atom when the SMILES can't be a transition state."""
    params = Chem.SmilesParserParams()
    params.removeHs = False
    params.sanitize = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES {smiles!r}")
    by_map = _by_map(mol)
    kinds: dict[int, str] = {}
    for key, pairs in (("partial", partial), ("hbond", hbond)):
        for pr in pairs:
            b = _bond(mol, by_map, pr, key)
            if b.GetIdx() in kinds:
                raise ValueError(f"transition_state: bond {pr[0]}-{pr[1]} is listed twice (partial and hbond)")
            t = b.GetBondType()
            if key == "partial" and t not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE):
                raise ValueError(f"transition_state.partial {pr[0]}-{pr[1]}: a {str(t).lower()} bond in the SMILES; "
                                 "a partial bond is written single (drawn dashed) or double (drawn solid + dashed)")
            if key == "hbond":
                if t != Chem.BondType.SINGLE:
                    raise ValueError(f"transition_state.hbond {pr[0]}-{pr[1]}: write the hydrogen bond as a single bond")
                if 1 not in (b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum()):
                    raise ValueError(f"transition_state.hbond {pr[0]}-{pr[1]}: a hydrogen bond needs an H atom at one end "
                                     f"([H:{pr[0]}]); use partial for a bond between other atoms")
            kinds[b.GetIdx()] = key
    if not kinds:
        raise ValueError("transition_state: list at least one bond under partial or hbond")
    weight = {}
    for b in mol.GetBonds():
        k = kinds.get(b.GetIdx())
        order = {Chem.BondType.SINGLE: 1, Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(b.GetBondType(), 1.5)
        weight[b.GetIdx()] = 0.0 if k == "hbond" else HALF[order] if k == "partial" else order
    ts_atoms = sorted({i for bi in kinds for i in (mol.GetBondWithIdx(bi).GetBeginAtomIdx(),
                                                   mol.GetBondWithIdx(bi).GetEndAtomIdx())})
    pt = Chem.GetPeriodicTable()
    h_count = {}
    for i in ts_atoms:
        a = mol.GetAtomWithIdx(i)
        used = sum(weight[b.GetIdx()] for b in a.GetBonds())
        vals = [v for v in pt.GetValenceList(a.GetAtomicNum()) if v >= 0]
        # every atom on a TS bond carries a map number, so it is bracketed: its H count is as written
        h = a.GetNumExplicitHs()
        top = max(vals or [0]) + abs(a.GetFormalCharge())
        if vals and used + h > top + 1e-9:
            raise ValueError(f"transition_state: atom {_name(a)} has {used + h:g} bonds counting partial bonds as "
                             f"half their order and hydrogen bonds as none; {a.GetSymbol()} takes at most {top}")
        h_count[i] = h
    # the chemistry: TS bonds out (partial doubles single), the rest sanitized as usual
    rw = Chem.RWMol(mol)
    for bi in sorted(kinds, reverse=True):
        b = rw.GetBondWithIdx(bi)
        if kinds[bi] == "partial" and b.GetBondType() == Chem.BondType.DOUBLE:
            b.SetBondType(Chem.BondType.SINGLE)
        else:
            rw.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    for i, h in h_count.items():
        a = rw.GetAtomWithIdx(i)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(h)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    reduced = rw.GetMol()
    reduced = chem._sanitize(reduced, kekule)
    # the drawing: the sanitized atoms with every TS bond back
    draw = Chem.RWMol(reduced)
    for bi, key in kinds.items():
        src = mol.GetBondWithIdx(bi)
        i, j = src.GetBeginAtomIdx(), src.GetEndAtomIdx()
        b = draw.GetBondBetweenAtoms(i, j)
        if b is None:
            draw.AddBond(i, j, Chem.BondType.SINGLE)
            b = draw.GetBondBetweenAtoms(i, j)
        b.SetBondType(src.GetBondType() if key == "partial" else Chem.BondType.SINGLE)
        b.SetProp(TS_PROP, key)
    for i in h_count:
        a = draw.GetAtomWithIdx(i)
        a.SetNumRadicalElectrons(0)  # the removed bonds left RDKit radicals: not electrons to draw
    out = draw.GetMol()
    out.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(out)
    return out




def _line_bonds(m: chem.Molecule, i: int) -> list[chem.Bond]:
    return [b for _, b in m.neighbors(i) if b.ts == "hbond" or (b.ts == "partial" and b.order == 1)]


def bridging(m: chem.Molecule) -> list[tuple[int, list[int], list[int]]]:
    """(center, [its two partial single / hydrogen-bond neighbours, by bond index], [its other neighbours])
    for each atom with exactly two such bonds, none of its bonds in a ring, at most three others."""
    out = []
    for a in m.atoms:
        line = _line_bonds(m, a.idx)
        nbs = m.neighbors(a.idx)
        if len(line) != 2 or len(nbs) > 5 or any(b.ring for _, b in nbs):
            continue
        ts_n = [b.other(a.idx) for b in sorted(line, key=lambda b: b.idx)]
        out.append((a.idx, ts_n, [j for j, _ in nbs if j not in ts_n]))
    return out


def _angle(p, c) -> float:
    """Screen angle (degrees, y down) of p seen from c."""
    return math.degrees(math.atan2(p[1] - c[1], p[0] - c[0]))


def _turn(d: float) -> float:
    return (d + 180.0) % 360.0 - 180.0


def _rotate_branch(m: chem.Molecule, c: int, n: int, deg: float) -> None:
    from .polymer import _side
    pc = m.atoms[c].p
    for k in _side(m, n, c):
        m.atoms[k].x, m.atoms[k].y = rotate_about(m.atoms[k].p, deg, pc)


def rotate_about(p, deg: float, c):
    t = math.radians(deg)
    x, y = p[0] - c[0], p[1] - c[1]
    return (c[0] + math.cos(t) * x - math.sin(t) * y, c[1] + math.sin(t) * x + math.cos(t) * y)


def finish(m: chem.Molecule, stereo: set[int], turn: bool, factor: float, bond_length: float) -> None:
    """A transition state's layout on its pt coordinates (module docstring), in place. `stereo`: atom
    indices at the narrow end's far side of a wedge or hash (they take the two slots off the line's
    upper side); `turn`: lay the first center with other bonds horizontal, its first partial
    neighbour on the left (no orientation given). Then the partial single and hydrogen bonds out of
    rings are made `factor` x bond_length long (the smaller side moves)."""
    centers = bridging(m)
    if turn:
        first = next(((c, ts_n) for c, ts_n, rest in centers if rest), None)
        if first is not None:
            c, ts_n = first
            pc = m.atoms[c].p
            d = _turn(180.0 - _angle(m.atoms[ts_n[0]].p, pc))
            for a in m.atoms:
                a.x, a.y = rotate_about(a.p, d, pc)
    for c, ts_n, rest in centers:
        pc = m.atoms[c].p
        theta = _angle(m.atoms[ts_n[0]].p, pc)
        want = {ts_n[0]: theta, ts_n[1]: theta + 180.0}
        if rest:
            best = None
            for rank, offsets in enumerate(OTHERS_DEG[len(rest)]):
                for perm in _perms(rest):
                    cost = sum(abs(_turn(theta + o - _angle(m.atoms[n].p, pc))) for n, o in zip(perm, offsets))
                    if len(rest) == 3 and perm[0] in stereo:  # a wedge or hash never takes the in-plane slot
                        cost += 1e6
                    if turn and rank:  # laid out by us: the in-plane bond up, as ts_x1.0
                        cost += 1e3
                    if best is None or cost < best[0]:
                        best = (cost, dict(zip(perm, (theta + o for o in offsets))))
            want.update(best[1])
        for n, t in want.items():
            d = _turn(t - _angle(m.atoms[n].p, pc))
            if abs(d) > 1e-9:
                _rotate_branch(m, c, n, d)
    from .polymer import stretch_bond
    for b in m.bonds:
        if b.ts and (b.ts == "hbond" or b.order == 1) and not b.ring:
            stretch_bond(m, b.a, b.b, factor, bond_length)


def _perms(xs: list[int]):
    import itertools
    return itertools.permutations(xs)


def dash_spans(u0: float, u1: float, target: float) -> list[tuple[float, float]]:
    """A dashed line from u0 to u1 as ChemDraw draws it (style-spec.md §19, ts_x1.0): an odd number of
    equal segments, dash first and last, dashes and gaps alike; the count whose segment is nearest
    `target` (ts.dash_length)."""
    span = u1 - u0
    if span <= 0:
        return []
    n = max(1, 2 * round((span / target - 1) / 2) + 1)
    cands = [k for k in (n - 2, n, n + 2) if k >= 1]
    n = min(cands, key=lambda k: (abs(span / k - target), k))
    s = span / n
    return [(u0 + 2 * k * s, u0 + (2 * k + 1) * s) for k in range((n + 1) // 2)]
