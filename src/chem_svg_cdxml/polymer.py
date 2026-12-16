"""Polymers (style-spec.md §17; polymer_x1.0): a spec's `polymer:` assembled into one RDKit mol.

A spec's `polymer:` (spec.Polymer) becomes one RDKit mol (assemble): the start group, the units
head to tail and the end group, each unit's first `*` its head (left) and its second its tail. A
missing end group leaves the unit's `*` as a bare chain end (POLY_END "dangling": drawn as a bond
to nowhere, written to CDXML as a plain carbon, as ChemDraw's references do). Each atom carries
its segment (POLY_SEG): 0 the start side, k unit k, n + 1 the end side; the bonds between
segments are the crossing bonds (and a random copolymer's slashed bonds). A unit's repeats (POLY_REP,
style-spec.md §17.2) and a crosslinked second chain (POLY_CHAIN 1) are marked here too.

The layout is polymer_layout.py (layout, chain_layout, orient); the brackets, subscripts and
stretched bonds on the drawn Molecule are polymer_marks.py (finish, stretch_bond).
"""

from __future__ import annotations

from rdkit import Chem

from . import chem
from .chem import POLY_CHAIN, POLY_END, POLY_REP, POLY_SEG  # atom props: segment; "dangling" / "wavy" chain end; repeat; chain


# --------------------------------------------------------------------------- assembly


def _piece(smiles: str, n_stars: int, what: str, repeats=()) -> tuple[Chem.Mol, list[int], list[tuple[set[int], list]]]:
    """A start group, unit or end group: its mol, its connection `*` atoms (unmapped) in SMILES order (a
    unit's head and tail first, then its grafts' free ends) and its repeats ((atoms, crossing bonds), as
    _repeat_atoms)."""
    try:
        mol = chem.parse_smiles(smiles)
    except ValueError as e:
        raise ValueError(f"polymer {what}: {e}") from None
    stars = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0 and not a.GetAtomMapNum()]
    reps = [_repeat_atoms(mol, r.atoms, stars, what, r.end) for r in repeats]
    inside = set().union(*(r[0] for r in reps)) if reps else set()
    ends = stars[n_stars:]
    if len(stars) < n_stars or (len(stars) > n_stars and not repeats):
        need = "two '*' (head, then tail)" if n_stars == 2 else "one '*' (the bond to the chain)"
        raise ValueError(f"polymer {what}: {smiles!r} has {len(stars)} '*'; it needs {need}")
    for r, (atoms, crossing) in zip(repeats, reps):
        if len(crossing) != 2:
            raise ValueError(f"polymer {what}: repeat {r.atoms}: {len(crossing)} bonds leave its atoms; a repeat is a "
                             "piece of chain with exactly two (its crossing bonds)")
    for k, s in enumerate(stars):
        a = mol.GetAtomWithIdx(s)
        if a.GetDegree() != 1 or a.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE:
            raise ValueError(f"polymer {what}: {smiles!r}: each '*' needs exactly one single bond")
        nb = a.GetNeighbors()[0].GetIdx()
        if k < n_stars and nb in inside:
            raise ValueError(f"polymer {what}: a repeat reaches the unit's {('head', 'tail')[k]} '*': leave an atom of "
                             "the unit between them (the repeat's brackets and the unit's would cross one bond)")
        if k >= n_stars and nb not in inside:
            raise ValueError(f"polymer {what}: '*' number {k + 1} isn't bonded to a repeat: a unit's first two '*' are "
                             "its head and tail, and any further '*' is a graft's free end, bonded to its repeat")
    return mol, stars[:n_stars], reps


def _repeat_atoms(mol: Chem.Mol, maps: list[int], stars: list[int], what: str,
                  end: int | None = None) -> tuple[set[int], list[tuple[int, int]]]:
    """A repeat inside a unit: its mapped atoms and every branch off them that holds no `*` and doesn't come back to
    them (a pendant phenyl), except the branch at the end group's first atom `end` (a map number); and the bonds
    leaving it, (inside atom, outside atom)."""
    by_map = chem.idx_by_map(mol)
    missing = [m for m in maps + ([end] if end is not None else []) if m not in by_map]
    if missing:
        raise ValueError(f"polymer {what}: repeat {maps}: no atom has map number {missing[0]}")
    core = {by_map[m] for m in maps}
    end_idx = by_map[end] if end is not None else None
    if end is not None and (end_idx in core or not any(nb.GetIdx() in core for nb in mol.GetAtomWithIdx(end_idx).GetNeighbors())):
        raise ValueError(f"polymer {what}: repeat {maps}: end {end} must be an atom outside the repeat, bonded to it "
                         "(the end group's first atom)")
    atoms = set(core)
    for i in core:
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            w = nb.GetIdx()
            if w in atoms or w == end_idx:
                continue
            side = set(branch(mol, w, i))
            if not side & set(stars) and not side & core:
                atoms |= side
    crossing = sorted((i, nb.GetIdx()) for i in atoms for nb in mol.GetAtomWithIdx(i).GetNeighbors()
                      if nb.GetIdx() not in atoms)
    return atoms, crossing


def assemble(p, chain: int = 0, first_rep: int = 1) -> Chem.Mol:
    """The polymer (spec.Polymer) as one Kekulé mol with POLY_SEG on every atom, POLY_END on bare chain ends
    (and a graft's free end), POLY_REP on the atoms of each repeat inside a unit (numbered from `first_rep`
    across the units) and, on a crosslinked chain (p.crosslink, assembled after this one), POLY_CHAIN 1.
    Atom maps must be unique across the pieces."""
    pieces = []  # (mol, head star, tail star, seg, repeats)
    if p.start:
        m, (s,), _ = _piece(p.start, 1, "start")
        pieces.append((m, None, s, 0, []))
    for k, u in enumerate(p.units, 1):
        m, (h, t), reps = _piece(u.smiles, 2, f"unit {k}", u.repeats)
        for r in u.repeats:
            if r.end is not None:  # a graft's end group: its first atom (PolymerRepeat.end)
                e = chem.idx_by_map(m)[r.end]
                m.GetAtomWithIdx(e).SetBoolProp(chem.POLY_GEND, True)
                inside = next(nb.GetIdx() for nb in m.GetAtomWithIdx(e).GetNeighbors()
                              if nb.GetAtomMapNum() in r.atoms)
                for i in branch(m, e, inside):  # its terminal carbons labeled: a bare line end reads as a free '*'
                    a = m.GetAtomWithIdx(i)
                    if a.GetAtomicNum() == 6 and a.GetDegree() == 1:
                        a.SetBoolProp(chem.POLY_GEND_C, True)
        pieces.append((m, h, t, k, reps))
    if p.end:
        m, (s,), _ = _piece(p.end, 1, "end")
        pieces.append((m, s, None, len(p.units) + 1, []))
    seen: dict[int, str] = {}
    for m, *_ in pieces:
        for a in m.GetAtoms():
            if a.GetAtomMapNum():
                if a.GetAtomMapNum() in seen:
                    raise ValueError(f"polymer: map number {a.GetAtomMapNum()} is used twice; "
                                     "atom maps must be unique across the start, units and end")
                seen[a.GetAtomMapNum()] = "x"
    combo, offs = Chem.Mol(), []
    rep = first_rep
    for m, _, _, seg, reps in pieces:
        for a in m.GetAtoms():
            a.SetIntProp(POLY_SEG, seg)
            if chain:
                a.SetIntProp(POLY_CHAIN, chain)
        for atoms, crossing in reps:
            for i in atoms:
                m.GetAtomWithIdx(i).SetIntProp(POLY_REP, rep)
            for i, j in crossing:
                o = m.GetAtomWithIdx(j)
                if o.GetAtomicNum() == 0 and not o.GetAtomMapNum():
                    o.SetProp(POLY_END, "dangling")  # a graft's free end (_piece refuses the head and tail here)
            rep += 1
        offs.append(combo.GetNumAtoms())
        combo = Chem.CombineMols(combo, m) if combo.GetNumAtoms() else Chem.Mol(m)
    rw = Chem.RWMol(combo)
    drop = []
    for (m1, _, t1, _, _), (m2, h2, _, _, _), o1, o2 in zip(pieces, pieces[1:], offs, offs[1:]):
        a = rw.GetAtomWithIdx(o1 + t1).GetNeighbors()[0].GetIdx()
        b = rw.GetAtomWithIdx(o2 + h2).GetNeighbors()[0].GetIdx()
        rw.AddBond(a, b, Chem.BondType.SINGLE)
        drop += [o1 + t1, o2 + h2]
    first, last = pieces[0], pieces[-1]
    for (m, h, t, seg, _), o, star, side in ((first, offs[0], first[1], 0), (last, offs[-1], last[2], len(p.units) + 1)):
        if star is not None:  # no end group on this side: the unit's '*' is a bare chain end
            a = rw.GetAtomWithIdx(o + star)
            a.SetProp(POLY_END, "dangling")
            a.SetIntProp(POLY_SEG, side)
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    if p.crosslink is not None:
        _crosslink(rw, p, chain, rep)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol, chem.SANITIZE_OPS)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def _crosslink(rw: Chem.RWMol, p, chain: int, rep: int) -> None:
    """The crosslinked chain (p.crosslink.polymer) added to `rw`, POLY_CHAIN 1 on its atoms, joined by the link
    bond between the map numbers p.crosslink.bond. A link atom's spare valence pays for the bond: a radical
    left by its bracket atom ([CH:9] on a chain), else one of its written H."""
    other = assemble(p.crosslink.polymer, chain + 1, rep)
    mine = chem.idx_by_map(rw)
    theirs = chem.idx_by_map(other)
    twice = sorted(set(mine) & set(theirs))
    if twice:
        raise ValueError(f"polymer: crosslink: map number {twice[0]} is used in both chains; atom maps must be unique")
    a_map, b_map = p.crosslink.bond
    if a_map not in mine:
        raise ValueError(f"polymer: crosslink bond: no atom of the first chain has map number {a_map}")
    if b_map not in theirs:
        raise ValueError(f"polymer: crosslink bond: no atom of the crosslinked chain has map number {b_map}")
    n = len(p.units)
    for who, idx, mol, units in (("first", mine[a_map], rw, n), ("crosslinked", theirs[b_map], other, len(p.crosslink.polymer.units))):
        seg = mol.GetAtomWithIdx(idx).GetIntProp(POLY_SEG)
        if not 1 <= seg <= units:
            raise ValueError(f"polymer: crosslink bond: atom {a_map if who == 'first' else b_map} is in the {who} "
                             "chain's start or end group; the link joins two repeat units")
    off = rw.GetNumAtoms()
    rw.InsertMol(other)
    i, j = mine[a_map], off + theirs[b_map]
    for k, m_ in ((i, a_map), (j, b_map)):
        a = rw.GetAtomWithIdx(k)
        if a.GetNumRadicalElectrons():
            a.SetNumRadicalElectrons(a.GetNumRadicalElectrons() - 1)
        elif a.GetNumExplicitHs():
            a.SetNumExplicitHs(a.GetNumExplicitHs() - 1)
        elif a.GetTotalNumHs() == 0:
            raise ValueError(f"polymer: crosslink bond: atom {m_} has no H or free valence for the link")
    rw.AddBond(i, j, Chem.BondType.SINGLE)


def segs(mol: Chem.Mol) -> list[int]:
    return [a.GetIntProp(POLY_SEG) if a.HasProp(POLY_SEG) else -1 for a in mol.GetAtoms()]


def is_polymer(mol: Chem.Mol) -> bool:
    return mol.GetNumAtoms() > 0 and mol.GetAtomWithIdx(0).HasProp(POLY_SEG)


def branch(mol: Chem.Mol, start: int, block: int) -> list[int]:
    """Atoms reached from `start` without passing `block` (start included), sorted."""
    seen, stack = {start}, [start]
    while stack:
        u = stack.pop()
        for nb in mol.GetAtomWithIdx(u).GetNeighbors():
            w = nb.GetIdx()
            if w != block and w not in seen:
                seen.add(w)
                stack.append(w)
    return sorted(seen)
