"""Polymers (style-spec.md §17; polymer_x1.0): repeat units in brackets, copolymers, chain ends.

A spec's `polymer:` (spec.Polymer) becomes one RDKit mol (assemble): the start group, the units
head to tail and the end group, each unit's first `*` its head (left) and its second its tail. A
missing end group leaves the unit's `*` as a bare chain end (POLY_END "dangling": drawn as a bond
to nowhere, written to CDXML as a plain carbon, as ChemDraw's references do). Each atom carries
its segment (POLY_SEG): 0 the start side, k unit k, n + 1 the end side; the bonds between
segments are the crossing bonds (and a random copolymer's slashed bonds).

orient() lays the backbone out horizontally, head on the left, pendants below (polymer_x1.0); the
backbone runs on through the start and end groups along their longest chain (_backbone).

finish() works on the drawn Molecule (pt), where label ink is known. Rules (§17), from
polymer_x1.0, whose brackets were placed by eye; round values in preset.polymer:
- A bracket crosses its crossing bond at the bond's midpoint (measured 0.44-0.52 of 14.4 pt)
  when that leaves min_gap_x to the enclosed ink. Otherwise the bond is stretched to
  crossing_stretch x bond_length keeping its rise (28.8 pt at 14.5 deg; the reference's at 15.0) and the
  bracket goes as far beyond the ink as the pair's other bracket at its midpoint (within
  min_gap_x..gap_x; else gap_x), the bond reaching at least half its old run past it.
- A random copolymer's bonds between units are crossing_stretch x long too, with a slash across
  their middle (slash_length, slash_angle clockwise from the bond); one bracket pair round all
  units, `ratio` centered below. Where a unit's label meets the next unit's ink across a slashed
  bond, upright pendant branches are mirrored about their bond to the backbone (_unclash_pendants).
- A block copolymer has a bracket pair per unit; on a junction bond the two brackets are
  block_gap apart (more if the left subscript needs it), each placed from its own block. A
  `bracket: false` unit between blocks has none: the brackets beside it take the end-group rule.
- Both brackets of the polymer reach from the highest enclosed ink (or crossing point) less
  gap_above to the lowest plus gap_below; the lip is lip_per_height x the bar (ChemDraw's).
- The subscript (n, m, 10, n-1: letters italic) sits label_dx right of each ']', its baseline
  label_drop below the bracket's bottom.

Several polymeric segments (style-spec.md §17.2, polymer_2_x1.0): a unit's repeats (POLY_REP) are nested on
its backbone or grafts off it (_graft_paths: hung from the stem as a zigzag across the backbone); their crossing
bonds are stretched and their brackets (RepeatMarks, round by default: brackets.bar_bracket) placed by
_place_repeats / _repeat_marks before the unit's own, whose ink includes them. A crosslinked chain (POLY_CHAIN 1) is
laid out and finished on its own and put one link bond below the first (_crosslink_layout, finish).

stretch_bond() is the general per-bond length override (spec bond_lengths). On a polymer, a
bond_lengths bond between segments (a junction or crossing bond) goes to finish() instead: it keeps
its rise, as a crossing_stretch bond does, and replaces crossing_stretch for that bond.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

from rdkit import Chem

from . import chem, richtext
from .chem import POLY_CHAIN, POLY_END, POLY_REP, POLY_SEG  # atom props: segment; "dangling" / "wavy" chain end; repeat; chain
from .decorations import subscript_runs
from .draw_mol import Drawer
from .geometry import Point, add, box_gap, length, mul, segment_box_dist, sub, union_box, unit
from .preset import Preset
CHAIN_STRETCH = 2.0  # chain_layout's stretched last bond: polymer.crossing_stretch (polymer_x1.0, 2.000; every preset)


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
    reps = [_repeat_atoms(mol, r.atoms, stars, what) for r in repeats]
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


def _repeat_atoms(mol: Chem.Mol, maps: list[int], stars: list[int], what: str) -> tuple[set[int], list[tuple[int, int]]]:
    """A repeat inside a unit: its mapped atoms and every branch off them that holds no `*` and doesn't come back to
    them (a pendant phenyl); and the bonds leaving it, (inside atom, outside atom)."""
    by_map = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    missing = [m for m in maps if m not in by_map]
    if missing:
        raise ValueError(f"polymer {what}: repeat {maps}: no atom has map number {missing[0]}")
    core = {by_map[m] for m in maps}
    atoms = set(core)
    for i in core:
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            w = nb.GetIdx()
            if w in atoms:
                continue
            side = set(_branch(mol, w, i))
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
    mine = {a.GetAtomMapNum(): a.GetIdx() for a in rw.GetAtoms() if a.GetAtomMapNum()}
    theirs = {a.GetAtomMapNum(): a.GetIdx() for a in other.GetAtoms() if a.GetAtomMapNum()}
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
        return (len(path), len(_branch(mol, w, u)), not carbonyl)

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
    from rdkit.Chem import rdDepictor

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
    m = chem.dative_as_single(mol)
    prefer = rdDepictor.GetPreferCoordGen()
    rdDepictor.SetPreferCoordGen(False)  # RDKit's depictor holds a coordMap exactly, at 1.5 A bonds
    try:
        rdDepictor.Compute2DCoords(m, coordMap=cmap)
    finally:
        rdDepictor.SetPreferCoordGen(prefer)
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
                if nb.GetIdx() not in atoms and nb.HasProp(POLY_END)]
        if not ends:
            raise ValueError("polymer: a repeat off the backbone is a graft and needs a free end: a further '*' "
                             "bonded to the repeat")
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


def _linear(atom) -> bool:
    """An sp atom (a triple bond, or two double bonds): its bonds run straight through it."""
    kinds = [b.GetBondType() for b in atom.GetBonds()]
    return Chem.BondType.TRIPLE in kinds or kinds.count(Chem.BondType.DOUBLE) >= 2


def _ring_systems(mol: Chem.Mol) -> list[set[int]]:
    systems: list[set[int]] = []
    for r in mol.GetRingInfo().AtomRings():
        s = set(r)
        for o in [o for o in systems if o & s]:
            s |= o
            systems.remove(o)
        systems.append(s)
    return systems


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
        return len(_branch(mol, start, block))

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
    from rdkit.Chem import rdDepictor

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
        m = chem.dative_as_single(mol)
        prefer = rdDepictor.GetPreferCoordGen()
        rdDepictor.SetPreferCoordGen(False)
        try:
            rdDepictor.Compute2DCoords(m, coordMap=cmap)
        finally:
            rdDepictor.SetPreferCoordGen(prefer)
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


def _branch(mol: Chem.Mol, start: int, block: int) -> list[int]:
    seen, stack = {start}, [start]
    while stack:
        u = stack.pop()
        for nb in mol.GetAtomWithIdx(u).GetNeighbors():
            w = nb.GetIdx()
            if w != block and w not in seen:
                seen.add(w)
                stack.append(w)
    return sorted(seen)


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
        branches = sorted((_branch(mol, j, i) for j in nbs), key=len)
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


# --------------------------------------------------------------------------- drawn geometry


@dataclass
class BracketPair:
    """One pair of repeat-unit brackets, in molecule coordinates: the bars' stroke centers x, the
    lips' top and bottom, the subscript, the enclosed atoms and the crossing bonds (bond idx,
    inner atom idx), left then right. `chain`: 1 on a crosslinked chain; `group`: the index of the pair
    whose CDXML <bracketedgroup> this one joins (a crosslink's two chains with one subscript), None for its own."""
    x: tuple[float, float]
    top: float
    bottom: float
    label: str
    atoms: list[int]
    crossing: list[tuple[int, int]]
    label_origin: Point = (0.0, 0.0)
    chain: int = 0
    group: int | None = None

    def shifted(self, d: Point) -> "BracketPair":
        return replace(self, x=(self.x[0] + d[0], self.x[1] + d[0]), top=self.top + d[1], bottom=self.bottom + d[1],
                       label_origin=add(self.label_origin, d))


@dataclass
class RepeatMarks:
    """A repeat inside a unit (style-spec.md §17.2): its two brackets as bars p0 -> p1, the content on the left of
    p0 -> p1 (y down; ChemDraw's BoundingBox), the near one (head or stem side) first; their shape (round |
    square), the subscript and its origin (on the far bracket), the repeat's atoms, its crossing bonds (bond
    idx, inner atom idx) near first, the pair it is nested in (index into PolymerMarks.pairs; None for a graft,
    written on its own as polymer_2_x1.0's) and whether it is a graft."""
    bars: list[tuple[Point, Point]]
    shape: str
    label: str
    atoms: list[int]
    crossing: list[tuple[int, int]]
    label_origin: Point
    nested_in: int | None
    graft: bool

    def shifted(self, d: Point) -> "RepeatMarks":
        return replace(self, bars=[(add(a, d), add(b, d)) for a, b in self.bars], label_origin=add(self.label_origin, d))


@dataclass
class PolymerMarks:
    """What a polymer draws besides its atoms and bonds (Molecule.polymer), in molecule coordinates."""
    kind: str
    pairs: list[BracketPair]
    slashes: list[tuple[int, Point, Point]] = field(default_factory=list)  # (bond idx, end, end)
    ratio: str | None = None
    ratio_origin: Point = (0.0, 0.0)  # its first glyph origin and baseline
    repeats: list[RepeatMarks] = field(default_factory=list)  # repeats inside units (nested, grafts)
    extra_ratios: list[tuple[str, Point]] = field(default_factory=list)  # a crosslinked chain's ratio

    def shifted(self, d: Point) -> "PolymerMarks":
        return replace(self, pairs=[pr.shifted(d) for pr in self.pairs],
                       slashes=[(bi, add(a, d), add(b, d)) for bi, a, b in self.slashes],
                       ratio_origin=add(self.ratio_origin, d), repeats=[r.shifted(d) for r in self.repeats],
                       extra_ratios=[(t, add(o, d)) for t, o in self.extra_ratios])


def _shift_from(m: chem.Molecule, seg: dict[int, int], s: int, dx: float) -> None:
    for a in m.atoms:  # seg holds one chain's atoms (a crosslinked chain moves on its own)
        if seg.get(a.idx, -1) >= s:
            a.x += dx


def _stretch_level(m: chem.Molecule, seg: dict[int, int], i: int, j: int, new_len: float) -> None:
    """Make bond i-j (j right of i, in the next segment) new_len long, keeping its rise: the
    segments from j's on move along x."""
    a, b = m.atoms[i], m.atoms[j]
    rise = b.y - a.y
    run = math.sqrt(max(new_len ** 2 - rise ** 2, 0.0))
    _shift_from(m, seg, seg[j], a.x + run - b.x)


def _ink(m: chem.Molecule, preset: Preset, atoms: set[int]) -> tuple:
    """Ink of the atoms' labels and of the bonds between them (their drawn lines and polygons)."""
    d = Drawer(m, preset)
    hw = preset.lengths.line_width / 2
    boxes = []
    for b in m.bonds:
        if b.a not in atoms or b.b not in atoms:
            continue
        g = d.bond_geometry(b)
        for i in (b.a, b.b):  # the main line (drawn as chains), to the atom or its label
            if i not in d.labels:
                x, y = m.atoms[i].p
                boxes.append((x - hw, y - hw, x + hw, y + hw))
        for v, u0, u1 in g.lines:
            p, q = g.frame.at(u0, v), g.frame.at(u1, v)
            boxes.append((min(p[0], q[0]) - hw, min(p[1], q[1]) - hw, max(p[0], q[0]) + hw, max(p[1], q[1]) + hw))
        if g.polygon:
            xs, ys = [p[0] for p in g.polygon], [p[1] for p in g.polygon]
            boxes.append((min(xs), min(ys), max(xs), max(ys)))
    for i in atoms:
        if i in d.labels:
            boxes += [r.bbox() for r in d.labels[i].runs if r.bbox()]
    if not boxes:  # a one-atom unit drawn bare (*C*): its point
        boxes = [(m.atoms[i].x - hw, m.atoms[i].y - hw, m.atoms[i].x + hw, m.atoms[i].y + hw) for i in atoms]
    return union_box(boxes)


def _unit_path(m: chem.Molecule, seg: dict[int, int], s: int) -> list[int]:
    """Unit s's backbone: its atoms from the one bonded to segment s - 1 to the one bonded to s + 1."""
    ends = []
    for t in (s - 1, s + 1):
        ends.append(next((b.a if seg.get(b.a) == s else b.b) for b in m.bonds if {seg.get(b.a), seg.get(b.b)} == {s, t}))
    prev = {ends[0]: ends[0]}
    queue = [ends[0]]
    while queue:
        u = queue.pop(0)
        for w, _ in m.neighbors(u):
            if seg.get(w) == s and w not in prev:
                prev[w] = u
                queue.append(w)
    path = [ends[1]]
    while path[-1] != ends[0]:
        path.append(prev[path[-1]])
    return path[::-1]


def _pendants(m: chem.Molecule, seg: dict[int, int], s: int) -> list[tuple[float, set[int]]]:
    """Unit s's pendant branches that hang straight up or down from its backbone and can be
    mirrored left to right: (x of the backbone atom, the branch's atoms). A branch with a wedge or
    hash from one of its atoms, or one that meets the backbone again (a ring), is left out."""
    path = _unit_path(m, seg, s)
    on = set(path)
    hw = 1e-3 * chem.STANDARD_BOND
    out = []
    for i in path:
        for j, _ in m.neighbors(i):
            if j in on or seg.get(j) != s or abs(m.atoms[j].x - m.atoms[i].x) > hw:
                continue
            br = chem.molecule_side_of(m, j, i)
            if br & on or any(b.stereo and b.a in br for b in m.bonds) or any(k not in seg for k in br):
                continue
            out.append((m.atoms[i].x, br))
    return out


def _clearance(m: chem.Molecule, preset: Preset, seg: dict[int, int], s: int) -> float:
    """The least distance from a label of unit s to the ink of unit s + 1, or the other way round
    (labels to labels and to bond lines; 0 where they meet)."""
    d = Drawer(m, preset)
    hw = preset.lengths.line_width / 2

    def ink(t):
        atoms = {i for i, k in seg.items() if k == t}
        labels = [r.bbox() for i in atoms if i in d.labels for r in d.labels[i].runs if r.bbox()]
        lines = []
        for b in m.bonds:
            if b.a in atoms and b.b in atoms:
                g = d.bond_geometry(b)
                lines += [(g.frame.at(u0, v), g.frame.at(u1, v)) for v, u0, u1 in g.lines]
                if g.polygon:
                    lines += list(zip(g.polygon, g.polygon[1:] + g.polygon[:1]))
        return labels, lines

    def gap(one, other):
        labels, _ = one
        o_labels, o_lines = other
        return min([box_gap(a, b) for a in labels for b in o_labels]
                   + [max(segment_box_dist(p, q, a) - hw, 0.0) for a in labels for p, q in o_lines], default=math.inf)

    a, b = ink(s), ink(s + 1)
    return min(gap(a, b), gap(b, a))


def _unclash_pendants(m: chem.Molecule, seg: dict[int, int], n: int, preset: Preset) -> None:
    """A random copolymer whose neighboring units' labels meet across a slashed bond (issues
    2026-12-07: the amide's NH2 on the acrylic acid's HO): its units' upright pendant branches
    mirrored left to right, each about its bond to the backbone, as few as clear every junction,
    keeping the arrangement with the most room (fewest junctions still meeting, then the largest
    least clearance, then fewest mirrored units). Nothing changes when no labels meet."""
    junctions = range(1, n)
    if all(_clearance(m, preset, seg, k) > 0 for k in junctions):
        return
    flippable = [s for s in range(1, n + 1) if _pendants(m, seg, s)]
    if len(flippable) > 6:
        flippable = flippable[:6]
    home = {a.idx: a.x for a in m.atoms}

    def mirror(units):
        for s in units:
            for x0, br in _pendants(m, seg, s):
                for i in br:
                    m.atoms[i].x = 2 * x0 - m.atoms[i].x

    best = None
    for mask in range(1 << len(flippable)):
        units = [s for b, s in enumerate(flippable) if mask >> b & 1]
        mirror(units)
        gaps = [_clearance(m, preset, seg, k) for k in junctions]
        score = (sum(g <= 0 for g in gaps), -min(gaps), len(units))
        if best is None or score < best[0]:
            best = (score, units)
        for a in m.atoms:
            a.x = home[a.idx]
    mirror(best[1])


def _bond_idx(m: chem.Molecule, i: int, j: int) -> int:
    return next(b.idx for b in m.bonds if {b.a, b.b} == {i, j})


def label_advance(text: str, preset: Preset) -> float:
    return richtext.layout_line(subscript_runs(text), 0.0, 0.0, preset.polymer.label_size, preset).advance


def finish(m: chem.Molecule, p, preset: Preset, lengths: dict[frozenset[int], float] | None = None) -> chem.Molecule:
    """Stretch the crossing bonds and place the brackets, subscripts, slashes and ratio (module
    docstring) on a drawn polymer Molecule; returns it with Molecule.polymer set. lengths: the
    spec's bond_lengths on bonds between segments ({atom idx pair}: factor), each made that long
    first, keeping its rise, and used in place of crossing_stretch wherever that bond is stretched.
    A crosslinked chain (p.crosslink) is finished on its own, then put back one link bond below its
    link atom, its brackets at least gap_x below the first chain's (style-spec.md §17.2)."""
    lengths = lengths or {}
    if p.crosslink is None:
        m.polymer = _finish_chain(m, p, preset, lengths, 0)
        return m
    link = next(b for b in m.bonds if m.atoms[b.a].chain != m.atoms[b.b].chain)
    a, b = (link.a, link.b) if m.atoms[link.a].chain == 0 else (link.b, link.a)
    first = _finish_chain(m, p, preset, lengths, 0, link_atom=a)
    second = _finish_chain(m, p.crosslink.polymer, preset, lengths, 1, link_atom=b)
    # the second chain's link atom one bond straight below the first's; then lower while its brackets come within
    # gap_x of the first's brackets or link branch, or its link branch within gap_x of the first's brackets
    L = preset.lengths.bond_length
    d = (m.atoms[a].x - m.atoms[b].x, m.atoms[a].y + L - m.atoms[b].y)
    g = preset.polymer.gap_x
    top2, bottom1 = min(pr.top for pr in second.pairs), max(pr.bottom for pr in first.pairs)
    need = [bottom1 + g - (top2 + d[1])]
    for chain, link_atom, sign in ((0, a, 1), (1, b, -1)):
        seg = {at.idx: at.seg for at in m.atoms if at.chain == chain}
        br = _link_branch(m, seg, link_atom)
        if br:
            box = _ink(m, preset, br)
            need.append(box[3] + g - (top2 + d[1]) if chain == 0 else bottom1 + g - (box[1] + d[1]))
    d = (d[0], d[1] + max(0.0, *need))
    for at in m.atoms:
        if at.chain == 1:
            at.x, at.y = at.x + d[0], at.y + d[1]
    second = second.shifted(d)
    if len(first.pairs) == len(second.pairs) == 1:
        _align_pairs(m, preset, first, second)
    off = len(first.pairs)
    one = len(first.pairs) == len(second.pairs) == 1 and first.pairs[0].label == second.pairs[0].label
    pairs = first.pairs + [replace(pr, chain=1, group=0 if one else None) for pr in second.pairs]
    repeats = first.repeats + [replace(r, nested_in=None if r.nested_in is None else r.nested_in + off)
                               for r in second.repeats]
    extra = first.extra_ratios + ([(second.ratio, second.ratio_origin)] if second.ratio else []) + second.extra_ratios
    m.polymer = PolymerMarks(p.kind, pairs, first.slashes + second.slashes, first.ratio, first.ratio_origin,
                             repeats, extra)
    return m


def _align_pairs(m: chem.Molecule, preset: Preset, first: "PolymerMarks", second: "PolymerMarks") -> None:
    """Line up the crosslinked chains' brackets, as polymer_2_x1.0's (x 238 / 238, 327 / 327.75): each side's
    inner bracket slides out along its crossing bond to the outer one (the reference's crossing points 0.57-0.73
    along the bond); where it would come within gap_x of the ink beyond the bond (a bare end's point, an end
    group), the atoms beyond move out, the bond lengthened with its rise kept (style-spec.md §17.2)."""
    g = preset.polymer.gap_x
    for k, sign in ((0, -1), (1, 1)):
        a, b = first.pairs[0], second.pairs[0]
        target = min(a.x[0], b.x[0]) if k == 0 else max(a.x[1], b.x[1])
        for marks in (first, second):
            pr = marks.pairs[0]
            dx = target - pr.x[k]
            if abs(dx) < 1e-9:
                continue
            bi, inner = pr.crossing[k]
            bd = m.bonds[bi]
            outer = bd.b if bd.a == inner else bd.a
            chain = {at.idx for at in m.atoms if at.chain == m.atoms[inner].chain}
            beyond = _side(m, outer, inner, chain)
            box = _ink(m, preset, beyond)
            room = (box[0] - g - target) if k == 1 else (target - (box[2] + g))
            if room < 0:
                for i in beyond:
                    m.atoms[i].x += sign * -room
            x = list(pr.x)
            x[k] = target
            cx_old = (pr.x[0] + pr.x[1]) / 2
            marks.pairs[0] = replace(pr, x=tuple(x),
                                     label_origin=(pr.label_origin[0] + (dx if k == 1 else 0.0), pr.label_origin[1]))
            shift = (x[0] + x[1]) / 2 - cx_old  # the ratio stays centered under its brackets
            if marks.ratio:
                marks.ratio_origin = (marks.ratio_origin[0] + shift, marks.ratio_origin[1])


def _side(m: chem.Molecule, start: int, block: int, allowed: set[int]) -> set[int]:
    """Atoms of `allowed` reached from `start` without entering `block` (one chain's molecule_side_of)."""
    seen, stack = {start}, [start]
    while stack:
        u = stack.pop()
        for w, _ in m.neighbors(u):
            if w != block and w not in seen and w in allowed:
                seen.add(w)
                stack.append(w)
    return seen


def _repeat_sets(m: chem.Molecule, chain: int) -> dict[int, list[int]]:
    out: dict[int, list[int]] = {}
    for a in m.atoms:
        if a.rep is not None and a.chain == chain:
            out.setdefault(a.rep, []).append(a.idx)
    return out


def _round_sagitta(chord: float, preset: Preset) -> float:
    r = preset.polymer.round_radius_per_chord * chord
    return r - math.sqrt(max(r * r - chord * chord / 4, 0.0))


def bar_ink(p0: Point, p1: Point, shape: str, preset: Preset) -> tuple:
    """The ink box of a bracket on bar p0 -> p1 (content on its left, y down): a square one's bar and lips
    (lip_per_height x its length), a round one's arc bulging away from the content."""
    hw = preset.bracket.stroke_width / 2
    u = unit(sub(p1, p0))
    n = (-u[1], u[0])  # toward the content
    c = length(sub(p1, p0))
    if shape == "round":
        sag = _round_sagitta(c, preset)
        apex = add(mul(add(p0, p1), 0.5), mul(n, -sag))
        pts = [p0, p1, apex]
    else:
        lip = preset.polymer.lip_per_height * c
        pts = [p0, p1, add(p0, mul(n, lip)), add(p1, mul(n, lip))]
    xs, ys = [q[0] for q in pts], [q[1] for q in pts]
    return (min(xs) - hw, min(ys) - hw, max(xs) + hw, max(ys) + hw)


def _repeat_marks(m: chem.Molecule, preset: Preset, atoms: list[int], crossing: list[tuple[int, int]], spec,
                  graft: bool, axis: Point) -> "RepeatMarks":
    """A repeat's brackets from the atoms' current places (style-spec.md §17.2): bars gap_x beyond the repeat's ink
    along the chain (`axis`: +x on the backbone, the graft's direction for a graft), reaching round_reach (round) or
    gap_above / gap_below (square) past the ink and the crossing points across it; the subscript label_dx out from
    the far bracket's end, label_drop past it (a graft's: label_dx in from its +x end, label_drop + 0.65 x
    label_size below the bar, polymer_2_x1.0's)."""
    pp = preset.polymer
    box = _ink(m, preset, set(atoms))
    near, far = crossing  # (bond idx, inner atom): near the head or stem first
    ax = abs(axis[0]) > abs(axis[1])  # along x
    lo, hi = (box[0], box[2]) if ax else (box[1], box[3])
    if (axis[0] if ax else axis[1]) < 0:
        lo, hi = hi, lo
    sgn = 1.0 if (axis[0] if ax else axis[1]) > 0 else -1.0
    t_near, t_far = lo - sgn * pp.gap_x, hi + sgn * pp.gap_x  # bar positions along the axis
    across = [box[1], box[3]] if ax else [box[0], box[2]]
    for (bi, inner), t in ((near, t_near), (far, t_far)):
        bd = m.bonds[bi]
        pa, pb = m.atoms[bd.a].p, m.atoms[bd.b].p
        k = 0 if ax else 1
        f = (t - pa[k]) / (pb[k] - pa[k]) if abs(pb[k] - pa[k]) > 1e-9 else 0.5
        across.append(pa[1 - k] + f * (pb[1 - k] - pa[1 - k]))
    if spec.shape == "round":
        r0, r1 = pp.round_reach, pp.round_reach
    else:
        r0, r1 = pp.gap_above, pp.gap_below
    c0, c1 = min(across) - r0, max(across) + r1
    if ax:  # vertical bars: '(' bottom -> top, ')' top -> bottom
        bars = [((t_near, c1), (t_near, c0)), ((t_far, c0), (t_far, c1))] if sgn > 0 else \
            [((t_near, c0), (t_near, c1)), ((t_far, c1), (t_far, c0))]
    else:  # horizontal bars across a graft: content between them
        bars = [((c0, t_near), (c1, t_near)), ((c1, t_far), (c0, t_far))] if sgn > 0 else \
            [((c1, t_near), (c0, t_near)), ((c0, t_far), (c1, t_far))]
    if ax:
        origin = (t_far + sgn * pp.label_dx, c1 + pp.label_drop)
    else:
        origin = (c1 - pp.label_dx, t_far + sgn * (pp.label_drop + GRAFT_LABEL_DROP * pp.label_size) if sgn > 0
                  else t_far - pp.label_drop)
    return RepeatMarks(bars, spec.shape, str(spec.label), sorted(atoms), [near, far], origin, None, graft)


FREE_END_CLEAR = 0.5  # pt (chosen on the 0.5 grid; the reference's 0.07): a graft pair's bracket ends this far above the free end
GRAFT_LABEL_DROP = 0.65  # x label_size, past label_drop: polymer_2_x1.0's m, 6.89 below its graft's far bar (by eye)


def _place_repeats(m: chem.Molecule, preset: Preset, seg: dict[int, int], p, chain: int,
                   lengths: dict[frozenset[int], float]) -> list[tuple[list[int], list[tuple[int, int]], object, bool, Point]]:
    """Stretch each repeat's crossing bonds (crossing_stretch x, the rise across the chain kept; the far side
    moves), and move the atoms beyond a bracket that comes within min_gap_x of them (style-spec.md §17.2).
    Returns each repeat's (atoms, crossing bonds near first, spec, graft, axis) for _repeat_marks."""
    pp = preset.polymer
    L = preset.lengths.bond_length
    mine = set(seg)
    specs = [r for u in p.units for r in u.repeats]
    sets = _repeat_sets(m, chain)
    out = []
    for (rid, atoms), spec in zip(sorted(sets.items()), specs):
        A = set(atoms)
        crossing = [(b.idx, b.a if b.a in A else b.b) for b in m.bonds if (b.a in A) != (b.b in A)
                    and b.a in mine and b.b in mine]
        s = seg[atoms[0]]
        path = set(_unit_path(m, seg, s))
        graft = not (A & path)
        if graft:
            def far_side(c):
                bd = m.bonds[c[0]]
                o = bd.b if bd.a == c[1] else bd.a
                return _side(m, o, c[1], mine)
            crossing.sort(key=lambda c: all(seg.get(k) == s for k in far_side(c)))  # the stem's first
            o_stem = (lambda bd, i: bd.b if bd.a == i else bd.a)(m.bonds[crossing[0][0]], crossing[0][1])
            o_free = (lambda bd, i: bd.b if bd.a == i else bd.a)(m.bonds[crossing[1][0]], crossing[1][1])
            d = sub(m.atoms[o_free].p, m.atoms[o_stem].p)
            axis = (0.0, 1.0 if d[1] > 0 else -1.0) if abs(d[1]) >= abs(d[0]) else (1.0 if d[0] > 0 else -1.0, 0.0)
        else:
            crossing.sort(key=lambda c: m.atoms[(lambda bd: bd.b if bd.a == c[1] else bd.a)(m.bonds[c[0]])].x)
            axis = (1.0, 0.0)
        k = 0 if abs(axis[0]) > 0 else 1
        for idx, (bi, inner) in enumerate(crossing):
            bd = m.bonds[bi]
            outer = bd.b if bd.a == inner else bd.a
            # the moving end: the repeat's side for the near bond, the outside for the far one
            fixed, mover = (outer, inner) if idx == 0 else (inner, outer)
            want = lengths.get(frozenset((bd.a, bd.b)), pp.crossing_stretch) * L
            have = length(sub(m.atoms[outer].p, m.atoms[inner].p))
            if have >= want - 1e-9:
                continue
            pf, pm = m.atoms[fixed].p, m.atoms[mover].p
            rise = pm[1 - k] - pf[1 - k]
            run = math.sqrt(max(want ** 2 - rise ** 2, 0.0)) * (1 if pm[k] >= pf[k] else -1)
            delta = (pf[k] + run) - pm[k]
            for i in _side(m, mover, fixed, mine):
                if k == 0:
                    m.atoms[i].x += delta
                else:
                    m.atoms[i].y += delta
        # clearance: the atom outside each crossing bond keeps min_gap_x from the bracket's ink
        rm = _repeat_marks(m, preset, atoms, crossing, spec, graft, axis)
        sgn = axis[k]
        for idx, ((bi, inner), bar) in enumerate(zip(crossing, rm.bars)):
            bd = m.bonds[bi]
            outer = bd.b if bd.a == inner else bd.a
            near_atoms = {outer}
            if graft and idx == 0:  # the near bracket clears the rest of its unit (the backbone's low vertices, whose
                # rise stretching keeps, and a linker to the graft) and the junction atoms beside it
                inside = _side(m, inner, outer, mine)
                near_atoms = ({i for i in mine if seg[i] == s} - inside) | {
                    w for i in path for w, _ in m.neighbors(i) if seg.get(w) is not None and seg[w] != s}
            ob = _ink(m, preset, near_atoms)
            bb = bar_ink(*bar, spec.shape, preset)
            if idx == 0:  # the outside lies before the bar along the axis
                need = (ob[2 + k] + pp.min_gap_x - bb[k]) if sgn > 0 else (bb[2 + k] + pp.min_gap_x - ob[k])
            else:
                need = (bb[2 + k] + pp.min_gap_x - ob[k]) if sgn > 0 else (ob[2 + k] + pp.min_gap_x - bb[k])
            if need > 1e-9:
                fixed, mover = (outer, inner) if idx == 0 else (inner, outer)
                for i in _side(m, mover, fixed, mine):
                    if k == 0:
                        m.atoms[i].x += sgn * need
                    else:
                        m.atoms[i].y += sgn * need
                rm = _repeat_marks(m, preset, atoms, crossing, spec, graft, axis)
        out.append((atoms, crossing, spec, graft, axis))
    return out


def _link_branch(m: chem.Molecule, seg: dict[int, int], link_atom: int | None) -> set[int]:
    """A crosslink's branch on one chain: the atoms off the unit's backbone on the way to the link atom (with
    whatever hangs on them); empty when the link atom is on the backbone (seg: the chain's atoms)."""
    if link_atom is None or seg.get(link_atom) is None:
        return set()
    path = _unit_path(m, seg, seg[link_atom])
    if link_atom in path:
        return set()
    prev, queue, stem = {link_atom: None}, [link_atom], None
    while queue and stem is None:
        u = queue.pop(0)
        for w, _ in m.neighbors(u):
            if w in seg and w not in prev:
                prev[w] = u
                if w in path:
                    stem = w
                    break
                queue.append(w)
    return _side(m, prev[stem], stem, set(seg)) if stem is not None else set()


def _finish_chain(m: chem.Molecule, p, preset: Preset, lengths: dict[frozenset[int], float], chain: int,
                  link_atom: int | None = None) -> "PolymerMarks":
    """finish() on one chain: its atoms only (a crosslink's other chain stays put). `link_atom`: the chain's end of a
    crosslink; the branch holding it (off the backbone) stays out of the brackets' heights (polymer_2_x1.0)."""
    pp = preset.polymer
    L = preset.lengths.bond_length
    seg = {a.idx: a.seg for a in m.atoms if a.chain == chain}
    n = len(p.units)

    def stretched(i: int, j: int) -> float:
        return lengths.get(frozenset((i, j)), pp.crossing_stretch) * L

    for pair in lengths:
        if not all(k in seg for k in pair) or len({seg[k] for k in pair}) < 2:
            continue
        i, j = sorted(pair, key=lambda k: seg[k])  # j in the next segment
        _stretch_level(m, seg, i, j, stretched(i, j))

    def junction(s: int) -> tuple[int, int]:
        for b in m.bonds:
            if {seg.get(b.a), seg.get(b.b)} == {s, s + 1}:
                return (b.a, b.b) if seg[b.a] == s else (b.b, b.a)
        raise ValueError(f"polymer: no bond joins segment {s} to {s + 1}")

    def along(i: int, j: int, dist: float) -> float:
        """x of the point dist from atom i toward atom j."""
        a, b = m.atoms[i].p, m.atoms[j].p
        return add(a, mul(unit(sub(b, a)), dist))[0]

    if p.kind != "block":
        groups = [list(range(1, n + 1))]
    else:  # a pair per bracketed unit; a bracket: false unit sits between two pairs
        groups = [[k] for k in range(1, n + 1) if p.units[k - 1].bracket]
    bracketed = {s for S in groups for s in S}
    labels = p.labels()
    if p.kind == "random":
        for k in range(1, n):
            _stretch_level(m, seg, *junction(k), stretched(*junction(k)))
        _unclash_pendants(m, seg, n, preset)
    reps = _place_repeats(m, preset, seg, p, chain, lengths)

    def ink(atoms: set[int], with_link: bool = True) -> tuple:
        """The atoms' ink and that of the repeats among them: brackets and subscripts (and the crosslink bond)."""
        boxes = [_ink(m, preset, atoms)]
        if with_link and link_atom is not None and link_atom in atoms:  # the crosslink bond, straight down (or up) one bond
            x, y = m.atoms[link_atom].p
            # padded so a bracket beside it keeps gap_x, its lip clear of the bond (min_gap_x is the bar's own floor)
            hw, dy = preset.lengths.line_width / 2 + pp.gap_x - pp.min_gap_x, (L if chain == 0 else -L)
            boxes.append((x - hw, min(y, y + dy), x + hw, max(y, y + dy)))
        for r_atoms, crossing, spec, graft, axis in reps:
            if set(r_atoms) <= atoms:
                rm = _repeat_marks(m, preset, r_atoms, crossing, spec, graft, axis)
                boxes += [bar_ink(*bar, rm.shape, preset) for bar in rm.bars]
                ln = richtext.layout_line(subscript_runs(rm.label), *rm.label_origin, pp.label_size, preset)
                boxes.append(ln.ink())
        return union_box(boxes)

    xs: list[tuple[float, float]] = []
    for g, S in enumerate(groups):
        lo, hi = S[0], S[-1]
        inside = {i for i, s in seg.items() if lo <= s <= hi}
        box = ink(inside)

        def mid_gap(i: int, j: int, own_len: bool) -> float:
            """Ink to a bracket at the midpoint of bond i (inside) - j, unstretched."""
            half = (length(sub(m.atoms[j].p, m.atoms[i].p)) if own_len else L) / 2
            x = along(i, j, half)
            return box[0] - x if x < box[0] else x - box[2]

        def beside_stretch(other: float) -> float:
            """A bracket beside a stretched bond: as far from the ink as the pair's other bracket at
            its bond's midpoint, within [min_gap_x, gap_x]; else gap_x."""
            return other if pp.min_gap_x <= other <= pp.gap_x else pp.gap_x

        left_mid = mid_gap(*junction(lo - 1)[::-1], lo - 1 not in bracketed)
        right_mid = mid_gap(*junction(hi), hi + 1 not in bracketed)
        # left bracket: on the bond from segment lo - 1
        outer, inner = junction(lo - 1)
        if lo - 1 not in bracketed:  # the start side or a bracketless segment
            run0 = abs(m.atoms[inner].x - m.atoms[outer].x)
            xl = along(inner, outer, length(sub(m.atoms[outer].p, m.atoms[inner].p)) / 2)
            if box[0] - xl < pp.min_gap_x:
                before = m.atoms[inner].x
                _stretch_level(m, seg, outer, inner, stretched(outer, inner))
                dx = m.atoms[inner].x - before
                xl = box[0] + dx - beside_stretch(right_mid)
                short = m.atoms[outer].x - (xl - run0 / 2)
                if short > 0:  # the bond must still reach half its old run past the bracket
                    _shift_from(m, seg, lo, short)
                    xl += short
            if lo - 1 > 0 or p.start:  # the drawn atoms outside keep min_gap_x from the bracket too
                ob = _ink(m, preset, {i for i, s in seg.items() if s == lo - 1})
                need = ob[2] + pp.min_gap_x - xl
                if need > 0:
                    _shift_from(m, seg, lo, need)
                    xl += need
        else:  # a block junction: this block's own place for '[', then the block moved block_gap from ']'
            own = along(inner, outer, L / 2)
            if box[0] - own < pp.min_gap_x:
                own = box[0] - beside_stretch(right_mid)
            gap = max(pp.block_gap, pp.label_dx + label_advance(labels[g - 1], preset) + pp.gap_x)
            dx = xs[-1][1] + gap - own
            _shift_from(m, seg, lo, dx)
            xl = own + dx
        # right bracket: on the bond to segment hi + 1
        inner, outer = junction(hi)
        box = ink(inside)
        run0 = abs(m.atoms[outer].x - m.atoms[inner].x)
        loose = hi + 1 not in bracketed  # the end side or a bracketless segment
        xr = along(inner, outer, (length(sub(m.atoms[outer].p, m.atoms[inner].p)) if loose else L) / 2)
        if xr - box[2] < pp.min_gap_x:
            xr = box[2] + beside_stretch(left_mid)
            if loose:
                _stretch_level(m, seg, inner, outer, stretched(inner, outer))
                short = (xr + run0 / 2) - m.atoms[outer].x
                if short > 0:
                    _shift_from(m, seg, hi + 1, short)
        if loose and (hi + 1 <= n or p.end):  # the drawn atoms outside keep min_gap_x from it
            ob = _ink(m, preset, {i for i, s in seg.items() if s == hi + 1})
            need = xr + pp.min_gap_x - ob[0]
            if need > 0:
                _shift_from(m, seg, hi + 1, need)
        xs.append((xl, xr))
    # heights: one span shared by the pairs (a pair holding a graft reaches past it as far as its graft needs)
    branch = _link_branch(m, seg, link_atom)
    spans = []
    pairs = []
    grafted = {i for r_atoms, _, _, graft, _ in reps if graft for i in r_atoms}
    for g, S in enumerate(groups):
        inside = {i for i, s in seg.items() if S[0] <= s <= S[-1]}
        box = ink(inside - branch - {w for i in inside & grafted for w, _ in m.neighbors(i)
                                     if m.atoms[w].end == "dangling"}, with_link=False)
        ys = [box[1], box[3]]
        crossing = []
        for (i, j), x in ((junction(S[0] - 1)[::-1], xs[g][0]), (junction(S[-1]), xs[g][1])):
            a, b = m.atoms[i].p, m.atoms[j].p  # i inside
            t = (x - a[0]) / (b[0] - a[0]) if abs(b[0] - a[0]) > 1e-9 else 0.5
            ys.append(a[1] + t * (b[1] - a[1]))
            crossing.append((_bond_idx(m, i, j), i))
        spans.append((min(ys), max(ys), bool(inside & grafted)))
        # a graft's free end is enclosed, as polymer_2_x1.0's y group (its atom 53; ChemDraw adds it on a re-save too:
        # gate phase 20); the backbone's ends are outside
        pairs.append(BracketPair(xs[g], 0.0, 0.0, labels[g], sorted(
            i for i in inside if m.atoms[i].end is None or any(w in grafted for w, _ in m.neighbors(i))), crossing))
    base = [sp for sp in spans if not sp[2]] or spans
    top, bottom = min(sp[0] for sp in base), max(sp[1] for sp in base)
    for g, (pr, sp) in enumerate(zip(pairs, spans)):
        pr.top = min(top, sp[0]) - pp.gap_above
        pr.bottom = max(bottom, sp[1]) + pp.gap_below
        # a graft's pair reaches down to its free end and stops FREE_END_CLEAR short, as polymer_2_x1.0's (213.50 to
        # the end's 213.57)
        free = [m.atoms[w].y for i in grafted if groups[g][0] <= seg[i] <= groups[g][-1]
                for w, _ in m.neighbors(i) if m.atoms[w].end == "dangling"]
        if sp[2] and free:
            pr.bottom = max(pr.bottom - pp.gap_below, min(free) - FREE_END_CLEAR)
        pr.label_origin = (pr.x[1] + pp.label_dx, pr.bottom + pp.label_drop)
    marks = PolymerMarks(p.kind, pairs)
    for r_atoms, crossing, spec, graft, axis in reps:
        rm = _repeat_marks(m, preset, r_atoms, crossing, spec, graft, axis)
        if not graft:  # nested in the pair holding it (CDXML: a <bracketedgroup> inside the pair's)
            rm.nested_in = next(k for k, pr in enumerate(pairs) if set(r_atoms) <= set(pr.atoms))
        marks.repeats.append(rm)
    if p.kind == "random":
        for k in range(1, n):
            i, j = junction(k)
            a, b = m.atoms[i].p, m.atoms[j].p
            mid = mul(add(a, b), 0.5)
            u = unit(sub(b, a))
            # slash_angle clockwise from a rising bond (y down), as polymer_x1.0's; on a falling bond the mirror
            # image (polymer_2_x1.0's lower crosslinked chain: -60.5 from horizontal), never upright
            t = math.radians(pp.slash_angle if u[0] * u[1] <= 0 else -pp.slash_angle)
            d = (u[0] * math.cos(t) - u[1] * math.sin(t), u[0] * math.sin(t) + u[1] * math.cos(t))
            h = mul(d, pp.slash_length / 2)
            marks.slashes.append((_bond_idx(m, i, j), sub(mid, h), add(mid, h)))
        if p.ratio:
            ln = richtext.layout_line(str(p.ratio), 0.0, 0.0, preset.text.caption_size, preset)
            ink_ = ln.ink()
            cx = (pairs[0].x[0] + pairs[0].x[1]) / 2
            marks.ratio = str(p.ratio)
            marks.ratio_origin = (cx - (ink_[0] + ink_[2]) / 2, pairs[0].bottom + pp.ratio_drop)
    return marks


# --------------------------------------------------------------------------- per-bond lengths


def stretch_bond(m: chem.Molecule, i: int, j: int, factor: float, bond_length: float) -> None:
    """Bond i-j made factor x bond_length long along its own direction: the side with fewer
    atoms moves. A ring bond can't be stretched."""
    b = next((bd for bd in m.bonds if {bd.a, bd.b} == {i, j}), None)
    if b is None:
        raise ValueError(f"atoms {m.atoms[i].id} and {m.atoms[j].id} are not bonded")
    if b.ring:
        raise ValueError(f"bond {m.atoms[i].id}-{m.atoms[j].id} is in a ring; only acyclic bonds can be stretched")
    side_j = chem.molecule_side_of(m, j, i)
    side_i = chem.molecule_side_of(m, i, j)
    move, fixed, mover = (side_j, i, j) if len(side_j) <= len(side_i) else (side_i, j, i)
    d = sub(m.atoms[mover].p, m.atoms[fixed].p)
    delta = mul(unit(d), factor * bond_length - length(d))
    for k in move:
        m.atoms[k].x += delta[0]
        m.atoms[k].y += delta[1]

