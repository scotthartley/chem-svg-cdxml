"""Graph walks shared by the layouts: atoms reached from one atom (a molecule's side of a bond, a
component), and ring systems merged from rings.

The caller gives the neighbours in its own order (RDKit's, a Molecule's, an adjacency dict), so each
walk visits the atoms as the copy it replaced did."""

from __future__ import annotations

from typing import Callable, Iterable


def reach(start: int, neighbors: Callable[[int], Iterable[int]],
          ok: Callable[[int, int], bool] | None = None) -> set[int]:
    """Atoms reached from `start` (depth first) along neighbors(u), stepping u -> w only where
    ok(u, w) (default: always)."""
    seen, stack = {start}, [start]
    while stack:
        u = stack.pop()
        for w in neighbors(u):
            if w not in seen and (ok is None or ok(u, w)):
                seen.add(w)
                stack.append(w)
    return seen


def merge_overlapping(sets: Iterable[set[int]]) -> list[set[int]]:
    """The sets merged while they share a member (rings into ring systems: fused, spiro and bridged
    rings are one), in the order each merged set was last extended. The sets are merged in place:
    give fresh ones."""
    out: list[set[int]] = []
    for s in sets:
        for o in [o for o in out if o & s]:
            out.remove(o)
            s |= o
        out.append(s)
    return out
