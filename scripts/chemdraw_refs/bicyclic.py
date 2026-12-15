"""Bridged bicyclic templates (style-spec.md §23, F3): bicyclic_x1.0."""

from __future__ import annotations

import itertools
import math
from pathlib import Path

from chem_svg_cdxml.geometry import length, sub

from .chair import _bond_z
from .core import REF_DIR, load, neighbors

BICYCLIC_REFS = ["bicyclic_x1.0"]


def _ang(v) -> float:
    """deg ccw from +x, y up."""
    return round(math.degrees(math.atan2(-v[1], v[0])), 2)


def cage(doc, frag: str) -> tuple[list[str], list[list[str]]] | None:
    """(bridgeheads [A, B], bridges as atom lists running from A to B, longest first) of a
    fragment's bicyclic ring system, or None. Ring atoms only: an atom is a ring atom when it lies
    on a cycle (doc bonds' `ring` flag)."""
    atoms = [a for a, at in doc.atoms.items() if at.frag == frag]
    ring_adj = {a: set() for a in atoms}
    for b in doc.bonds:
        if b.frag == frag and b.ring:
            ring_adj[b.a].add(b.b)
            ring_adj[b.b].add(b.a)
    heads = [a for a in atoms if len(ring_adj[a]) == 3]
    if len(heads) != 2:
        return None
    a, b = sorted(heads, key=lambda h: int(h))
    bridges = []
    for first in sorted(ring_adj[a], key=int):
        path, prev = [], a
        cur = first
        while cur != b:
            path.append(cur)
            nxt = [w for w in ring_adj[cur] if w != prev]
            if len(nxt) != 1:
                return None
            prev, cur = cur, nxt[0]
        bridges.append(path)
    if len(bridges) != 3:
        return None
    bridges.sort(key=lambda p: -len(p))  # stable: ties keep the A-neighbor order
    return [a, b], bridges


def _order(heads, bridges) -> list[str]:
    return heads + [x for p in bridges for x in p]


def _key(bridges) -> str:
    return ".".join(str(len(p)) for p in bridges)


def _automorphisms(bridges) -> list[tuple[bool, tuple[int, ...]]]:
    """Ways to relabel a cage onto itself: swap the bridgeheads (bridges reversed) and permute
    bridges of the same length. (swap, permutation of bridge indices)."""
    n = [len(p) for p in bridges]
    out = []
    for perm in itertools.permutations(range(3)):
        if all(n[perm[k]] == n[k] for k in range(3)):
            for swap in (False, True):
                out.append((swap, perm))
    return out


def _relabel(heads, bridges, swap, perm):
    h = heads[::-1] if swap else heads
    bs = [bridges[perm[k]][::-1] if swap else bridges[perm[k]] for k in range(3)]
    return h, bs


def bicyclic_summary(name: str = "bicyclic_x1.0", ref_dir: Path = REF_DIR) -> dict:
    """Per fragment: the cage (bridge lengths a.b.c, longest first), its vertices per bond length
    from bridgehead A (y down; order A, B, then each bridge from A to B), bond lengths per bond
    length, the crossings (front by Z, as vertex pairs), wedges (Display, narrow end first),
    labeled ring atoms, and the substituents (bond direction deg ccw from +x, y up, length per bond
    length). Fragments with the same cage as an earlier one: the fit of their cage onto it (max
    residual pt, translation only, over the cage's automorphisms), so derived drawings (camphor on
    norbornane) can be checked against their parent."""
    doc = load(name, ref_dir)
    z, pairs = _bond_z(name, ref_dir)
    L = float(doc.settings["BondLength"])
    out, first = [], {}
    for fid in doc.fragments:
        c = cage(doc, fid)
        if c is None:
            continue
        heads, bridges = c
        order = _order(heads, bridges)
        idx = {a: k for k, a in enumerate(order)}
        o = doc.atoms[heads[0]].p
        verts = [tuple(round(v / L, 4) for v in sub(doc.atoms[a].p, o)) for a in order]
        fb = [b for b in doc.bonds if b.frag == fid]
        cage_bonds = [b for b in fb if b.a in idx and b.b in idx]
        row = {"fragment": fid, "cage": _key(bridges), "vertices": verts,
               "x_span": round(max(v[0] for v in verts) - min(v[0] for v in verts), 3),
               "bond_lengths": {f"{idx[b.a]}-{idx[b.b]}": round(length(sub(doc.atoms[b.b].p, doc.atoms[b.a].p)) / L, 3)
                                for b in cage_bonds},
               "labels": {idx[a]: doc.atoms[a].label for a in order if doc.atoms[a].label}}
        cross = []
        for p in sorted(pairs, key=sorted):
            bs = [b for b in fb if b.id in p]
            if len(bs) != 2:
                continue
            front = max(bs, key=lambda b: z[b.id])
            rear = next(b for b in bs if b is not front)
            cross.append({"front": sorted([idx[front.a], idx[front.b]]), "rear": sorted([idx[rear.a], idx[rear.b]])})
        row["crossings"] = cross
        row["wedges"] = [{"bond": [idx[b.a], idx[b.b]], "display": b.display} for b in cage_bonds if b.display]
        subs = []
        for a in order:
            for w in neighbors(doc, a):
                if w in idx:
                    continue
                d = sub(doc.atoms[w].p, doc.atoms[a].p)
                bond = next(b for b in fb if {b.a, b.b} == {a, w})
                subs.append({"on": idx[a], "atom": doc.atoms[w].label or "C", "order": bond.order,
                             "dir_deg": _ang(d), "length": round(length(d) / L, 3)})
        row["substituents"] = subs
        row["view"] = "flat" if _flat(verts) else "perspective"
        parent = first.get((row["cage"], _flat(verts)))
        if parent is None:
            first[(row["cage"], _flat(verts))] = (fid, heads, bridges, verts)
        else:
            pfid, ph, pb, pv = parent
            best = None
            for swap, perm in _automorphisms(bridges):
                h, bs = _relabel(heads, bridges, swap, perm)
                pts = [sub(doc.atoms[a].p, doc.atoms[h[0]].p) for a in _order(h, bs)]
                res = max(length(sub((p[0] / L, p[1] / L), q)) for p, q in zip(pts, pv)) * L
                if best is None or res < best[0]:
                    best = (res, swap, perm)
            row["same_as"] = {"fragment": pfid, "max_residual_pt": round(best[0], 3),
                              "bridgeheads_swapped": best[1], "bridge_order": list(best[2])}
        out.append(row)
    return {"bond_length": L, "fragments": out}


def _flat(verts) -> bool:
    """The flat views (bicyclic_x1.0's second row) draw the two longest bridges as a regular
    hexagon, the bridgeheads para (2.0 bond lengths apart); the perspective views have them
    ≤ 1.3 apart."""
    return length(verts[1]) > 1.8
